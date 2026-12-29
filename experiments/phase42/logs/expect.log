# Phase 42: the expectations

Written by `experiments/phase42_expect.py` from 3660 replications.

- **E1**: NOT met. the true textbook form rejected (lack of fit u2 / J): addlog n=2000: 0.048 / 0.012; translog n=2000: 0.048 / 0.016; translog n=8000: 0.100 / 0.067
- **E2 (a predicted loss)**: NOT met. D closer than pli, ratio of the medians: addlog 34 of 250 (13.6%), 1.159; quaids 124 of 250 (49.6%), 1.048
- **E3**: met. D closer than pli, ratio of the medians: translog 137 of 250 (54.8%), 1.025; pli3 165 of 250 (66.0%), 0.953; rbf 126 of 250 (50.4%), 1.043
- **E4**: met. D closer than pli, ratio of the medians: lib 158 of 250 (63.2%), 0.950; sr 209 of 250 (83.6%), 0.852
- **E5**: met. D closer than the spline of cross-validation, pooled: 1220 of 1693 (72.1%); ratio of the medians: addlog 0.802, translog 0.919, quaids 0.886, pli3 0.912, rbf 0.902, lib 0.841, sr 0.839; over the spline of the larger grid: addlog 0.769, translog 0.912, quaids 0.843, pli3 0.901, rbf 0.860, lib 0.815, sr 0.821
- **E6 (a predicted loss)**: met. D closer than the fixed translog where it is true: n=2000 42 of 250 (16.8%); n=8000 14 of 120 (11.7%)
- **E7**: met. median function error over that of D: OLS translog addlog 4.54, translog 3.26, quaids 4.22, pli3 3.14, rbf 3.04, lib 3.70, sr 3.11; 2SLS translog addlog 1.57, translog 0.96, quaids 1.25, pli3 1.28, rbf 1.19, lib 1.41, sr 1.31
- **E8**: NOT met. coverage of I (elasticity; size effect): addlog 191 of 200 (95.5%); 193 of 200 (96.5%); translog 184 of 200 (92.0%); 189 of 200 (94.5%); quaids 186 of 200 (93.0%); 195 of 200 (97.5%); lib 178 of 200 (89.0%); 193 of 200 (96.5%)
- **E9 (a predicted shortfall)**: NOT met. coverage of I, elasticity: sr 159 of 200 (79.5%); pli3 173 of 200 (86.5%); rbf 180 of 200 (90.0%); size effect (no expectation): sr 189 of 200 (94.5%); pli3 187 of 200 (93.5%); rbf 115 of 200 (57.5%)
- **E10**: NOT met. median length of I over that of pli: addlog 1.09, translog 1.14, quaids 1.05, lib 1.19; over the spline, tuning held: addlog 1.02, translog 1.10, quaids 1.03, lib 1.12; over the spline, tuning chosen again: addlog 0.32, translog 0.34, quaids 0.31, lib 0.39
- **E11**: met. median share of the resamples in which no form passes: addlog 0.64, translog 0.68, quaids 0.66, lib 0.69; coverage pooled over the listed truths: I 92.4%, tests held 92.0%
- **E12**: NOT met. n = 8,000: translog: an average reported in 77%, D closer than pli 81 of 120 (67.5%), error over pli's 0.771, over the spline's 1.004, I covers 57 of 60 (95.0%), length over pli's 1.03; pli3: an average reported in 71%, D closer than pli 110 of 120 (91.7%), error over pli's 0.793, over the spline's 1.267, I covers 53 of 60 (88.3%), length over pli's 0.90; rbf: an average reported in 48%, D closer than pli 75 of 120 (62.5%), error over pli's 0.969, over the spline's 1.028, I covers 47 of 60 (78.3%), length over pli's 1.17; sr: an average reported in 77%, D closer than pli 117 of 120 (97.5%), error over pli's 0.588, over the spline's 0.945, I covers 54 of 60 (90.0%), length over pli's 0.82; rbf, the size effect: I covers 35 of 60 (58.3%)
- **E13**: NOT met. endo: I covers 173 of 200 (86.5%), the OLS interval 0 of 200 (0.0%), error of D over that of pli translog 1.06, rbf 1.09; cfout (a predicted loss): error of D over that of pli translog 2.15, rbf 2.05; the check rejects in 2.6%
- **E14**: NOT met. with the searches over without: listed truths, median ratio 1.055 (160 replications); sr: closer with the searches in 27 of 38 (71.1%) at n = 2,000 and 31 of 36 (86.1%) at n = 8,000
- **E15**: met. median function error, the procedure 0.103; 3 forms 0.104, 10 forms 0.103, level 1% 0.102, level 10% 0.103, offset 1 0.103, offset 3 0.103, jv4 0.102, jv7 0.103, starts5 0.103
- **E16**: NOT met. I with 99 resamples covers 52 of 60 (86.7%), median length 0.126; with 399 50 of 60 (83.3%), 0.115
- **E17**: met. n = 32,000, median function error: translog: D 0.021, pli 0.019, fixed translog 0.019, spline 0.028; rbf: D 0.053, pli 0.071, fixed translog 0.070, spline 0.053; sr: D 0.046, pli 0.039, fixed translog 0.095, spline 0.047
- **E18**: met. cfout1: error of D over that of pli 1.036, over that of D in the base cell 0.993; I covers 98 of 100 (98.0%); the check rejects in 1.6%

## The applications

- **A1**: met. D reports an average for 2 of 8 shares; the check rejects for 6
- **A2**: met. food at home: elasticity of D 0.453, of the spline 0.453
- **A5**: NOT met. food at home, length of the interval for the elasticity: I 0.103, pli 0.036, the spline with its tuning chosen again 0.100
- **A4**: met. food at home: share of D outside [0, 1] at 0.0001 of the households; elasticity negative at 0.0000 of the interior households
- **A3**: met. BDP: D the same True, length with 999 resamples over that with 99: 1.02; E95: D the same True, length with 999 resamples over that with 99: 0.93; SHIW: D the same True, length with 999 resamples over that with 99: 0.96
