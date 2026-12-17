# Phase 31: the draws of the design

Written by `experiments/phase31.py --part check`. No search and no estimate: the samples are drawn and compared, together with the design samples of Phases 26, 27 and 30.

- Hashed seeds of the samples and fresh samples: 444 of this phase (design and trial) and 6404 of the design and trial units of Phases 26, 27 and 30; all distinct: **True**; seed texts in common: 0.
- Derived seeds (work and searches): 888 of this phase and 18703 of Phases 26, 27 and 30; all distinct: **True**.
- Seed indices of this phase's design: [20, 21, 22, 23, 24, 25, 26, 27]; of the designs of Phases 26, 27 and 30: [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19]; of their trials: [1990500, 1990530]; of this phase's trial: [1990531].
- No seed index of this phase's design was used by the design of an earlier phase: **True**.
- Every sample is of the cell `het` (het = 0.5) with n = 1,000: **True**.
- regressors X: 432 distinct arrays among 432 samples of this phase (samples and fresh samples): **True**.
- instruments Z: 432 distinct arrays among 432 samples of this phase (samples and fresh samples): **True**.
- first-stage shocks v: 432 distinct arrays among 432 samples of this phase (samples and fresh samples): **True**.
- structural errors u: 432 distinct arrays among 432 samples of this phase (samples and fresh samples): **True**.
- Arrays in common with the 6336 design samples and fresh samples of Phases 26, 27 and 30 (regenerated here: 3888 of Phase 26, 864 of Phase 27, 1584 of Phase 30): X 0, Z 0, v 0, u 0: **True**.
- n = 1,000: 432 samples; largest absolute correlation between the first instruments of two samples 0.142, between their errors 0.155 (bound 6/sqrt(n) = 0.190): **True**.
- First-stage R^2 of log x0 on its instrument, mean over 432 draws 0.5013 (min 0.4361, max 0.5674); pi^2/(pi^2+1) = 0.5000: **True**.
- Heteroskedasticity: slope of ln|u| on zbar (the standardised sum of the instruments), mean over 432 draws 0.5016 (min 0.3973, max 0.6068); het = 0.5: **True**.
