# Phase 42: the expectations (TRIAL records: a test of the script)

Written by `experiments/phase42_expect.py` from 134 replications.

- **E1**: NOT met. the true textbook form rejected (lack of fit u2 / J): addlog n=2000: 0.111 / 0.111; translog n=2000: 0.083 / 0.000; translog n=8000: 0.000 / 0.000
- **E2 (a predicted loss)**: met. D closer than pli, ratio of the medians: addlog 2 of 9 (22.2%), 1.215; quaids 2 of 9 (22.2%), 1.048
- **E3**: met. D closer than pli, ratio of the medians: translog 5 of 12 (41.7%), 0.973; pli3 8 of 10 (80.0%), 0.973; rbf 5 of 12 (41.7%), 1.008
- **E4**: met. D closer than pli, ratio of the medians: lib 7 of 9 (77.8%), 0.893; sr 10 of 15 (66.7%), 0.933
- **E5**: met. D closer than the spline of cross-validation, pooled: 48 of 71 (67.6%); ratio of the medians: addlog 0.698, translog 0.943, quaids 0.706, pli3 0.907, rbf 0.969, lib 0.916, sr 0.929; over the spline of the larger grid: addlog 0.698, translog 0.943, quaids 0.668, pli3 0.788, rbf 0.885, lib 0.916, sr 0.929
- **E6 (a predicted loss)**: met. D closer than the fixed translog where it is true: n=2000 4 of 12 (33.3%); n=8000 0 of 7 (0.0%)
- **E7**: met. median function error over that of D: OLS translog addlog 4.97, translog 3.45, quaids 3.41, pli3 3.20, rbf 3.18, lib 3.42, sr 2.79; 2SLS translog addlog 2.08, translog 1.38, quaids 1.46, pli3 1.33, rbf 1.12, lib 1.31, sr 1.31
- **E8**: NOT met. coverage of I (elasticity; size effect): addlog -; -; translog 3 of 3 (100.0%); 3 of 3 (100.0%); quaids -; -; lib -; -
- **E9 (a predicted shortfall)**: NOT met. coverage of I, elasticity: sr 5 of 6 (83.3%); pli3 1 of 1 (100.0%); rbf 2 of 3 (66.7%); size effect (no expectation): sr 6 of 6 (100.0%); pli3 1 of 1 (100.0%); rbf 2 of 3 (66.7%)
- **E10**: NOT met. median length of I over that of pli: addlog nan, translog 1.07, quaids nan, lib nan; over the spline, tuning held: addlog nan, translog 1.07, quaids nan, lib nan; over the spline, tuning chosen again: addlog nan, translog 0.31, quaids nan, lib nan
- **E11**: NOT met. median share of the resamples in which no form passes: addlog nan, translog 0.73, quaids nan, lib nan; coverage pooled over the listed truths: I 100.0%, tests held 100.0%
- **E12**: met. n = 8,000: translog: an average reported in 100%, D closer than pli 6 of 7 (85.7%), error over pli's 0.968, over the spline's 1.371, I covers 1 of 1 (100.0%), length over pli's 1.53; pli3: an average reported in 29%, D closer than pli 5 of 7 (71.4%), error over pli's 0.896, over the spline's 1.494, I covers 1 of 1 (100.0%), length over pli's 0.68; rbf: an average reported in 71%, D closer than pli 7 of 7 (100.0%), error over pli's 0.947, over the spline's 1.085, I covers 1 of 1 (100.0%), length over pli's 0.68; sr: an average reported in 86%, D closer than pli 7 of 7 (100.0%), error over pli's 0.548, over the spline's 0.900, I covers 1 of 1 (100.0%), length over pli's 1.72; rbf, the size effect: I covers 0 of 1 (0.0%)
- **E13**: NOT met. endo: I covers 3 of 3 (100.0%), the OLS interval 0 of 3 (0.0%), error of D over that of pli translog 1.06, rbf nan; cfout (a predicted loss): error of D over that of pli translog 3.52, rbf 2.64; the check rejects in 0.0%
- **E14**: NOT met. with the searches over without: listed truths, median ratio nan (0 replications); sr: closer with the searches in 2 of 3 (66.7%) at n = 2,000 and - at n = 8,000
- **E15**: NOT met. median function error, the procedure 0.109; 3 forms 0.109, 10 forms 0.108, level 1% 0.105, level 10% 0.111, offset 1 0.103, offset 3 0.103, jv4 0.091, jv7 0.091, starts5 0.091
- **E16**: NOT met. I with 99 resamples covers 1 of 1 (100.0%), median length 0.102; with 399 0 of 1 (0.0%), 0.090
- **E17**: met. n = 32,000, median function error: translog: D 0.025, pli 0.025, fixed translog 0.025, spline 0.043; rbf: D 0.055, pli 0.073, fixed translog 0.073, spline 0.055; sr: D 0.045, pli 0.039, fixed translog 0.100, spline 0.045
- **E18**: not yet. cfout1: error of D over that of pli nan, over that of D in the base cell nan; I covers -; the check rejects in nan%

## The applications

- **A1**: NOT met. D reports an average for 1 of 1 shares; the check rejects for 0
- **A2**: NOT met. food at home: elasticity of D 0.510, of the spline 0.532
- **A5**: met. food at home, length of the interval for the elasticity: I 0.080, pli 0.072, the spline with its tuning chosen again 0.290
- **A4**: met. food at home: share of D outside [0, 1] at 0.0013 of the households; elasticity negative at 0.0030 of the interior households
- **A3**: not yet. the Engel samples: no record (the trial runs on the development sample)
