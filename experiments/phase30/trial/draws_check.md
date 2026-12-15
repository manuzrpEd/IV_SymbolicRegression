# Phase 30: the draws of the trial

Written by `experiments/phase30.py --part check`. No search and no estimate: the samples are drawn and compared, together with the design samples of Phases 26 and 27.

- Hashed seeds of the samples and fresh samples: 22 of this phase and 4798 of the design and trial units of Phases 26 and 27; all distinct: **True**; seed texts in common: 0.
- Derived seeds (work and searches): 44 of this phase and 15491 of Phases 26 and 27; all distinct: **True**.
- Seed indices of this phase's design: [12, 13, 14, 15, 16, 17, 18, 19]; of the designs of Phases 26 and 27: [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]; of their trials: [1990500]; of this phase's trial: [1990530].
- regressors X: 22 distinct arrays among 22 samples of this phase (samples and fresh samples): **True**.
- instruments Z: 22 distinct arrays among 22 samples of this phase (samples and fresh samples): **True**.
- first-stage shocks v: 22 distinct arrays among 22 samples of this phase (samples and fresh samples): **True**.
- structural errors u: 22 distinct arrays among 22 samples of this phase (samples and fresh samples): **True**.
- Arrays in common with the 4752 design samples and fresh samples of Phases 26 and 27 (regenerated here): X 0, Z 0, v 0, u 0: **True**.
- n = 500: 6 samples; largest absolute correlation between the first instruments of two samples 0.093, between their errors 0.077 (bound 6/sqrt(n) = 0.268): **True**.
- n = 1,000: 10 samples; largest absolute correlation between the first instruments of two samples 0.082, between their errors 0.064 (bound 6/sqrt(n) = 0.190): **True**.
- n = 2,000: 6 samples; largest absolute correlation between the first instruments of two samples 0.043, between their errors 0.049 (bound 6/sqrt(n) = 0.134): **True**.
- pi = 0.4: first-stage R^2 of log x0 on its instrument, mean over 2 draws 0.1299 (min 0.1249, max 0.1349); pi^2/(pi^2+1) = 0.1379: **True**.
- pi = 0.6: first-stage R^2 of log x0 on its instrument, mean over 2 draws 0.2719 (min 0.2665, max 0.2773); pi^2/(pi^2+1) = 0.2647: **True**.
- pi = 1: first-stage R^2 of log x0 on its instrument, mean over 18 draws 0.5006 (min 0.4619, max 0.5248); pi^2/(pi^2+1) = 0.5000: **True**.
