# Phase 30: the draws of the design

Written by `experiments/phase30.py --part check`. No search and no estimate: the samples are drawn and compared, together with the design samples of Phases 26 and 27.

- Hashed seeds of the samples and fresh samples: 1606 of this phase (design and trial) and 4798 of the design and trial units of Phases 26 and 27; all distinct: **True**; seed texts in common: 0.
- Derived seeds (work and searches): 3212 of this phase and 15491 of Phases 26 and 27; all distinct: **True**.
- Seed indices of this phase's design: [12, 13, 14, 15, 16, 17, 18, 19]; of the designs of Phases 26 and 27: [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]; of their trials: [1990500]; of this phase's trial: [1990530].
- regressors X: 1584 distinct arrays among 1584 samples of this phase (samples and fresh samples): **True**.
- instruments Z: 1584 distinct arrays among 1584 samples of this phase (samples and fresh samples): **True**.
- first-stage shocks v: 1584 distinct arrays among 1584 samples of this phase (samples and fresh samples): **True**.
- structural errors u: 1584 distinct arrays among 1584 samples of this phase (samples and fresh samples): **True**.
- Arrays in common with the 4752 design samples and fresh samples of Phases 26 and 27 (regenerated here): X 0, Z 0, v 0, u 0: **True**.
- n = 500: 432 samples; largest absolute correlation between the first instruments of two samples 0.187, between their errors 0.217 (bound 6/sqrt(n) = 0.268): **True**.
- n = 1,000: 720 samples; largest absolute correlation between the first instruments of two samples 0.163, between their errors 0.144 (bound 6/sqrt(n) = 0.190): **True**.
- n = 2,000: 432 samples; largest absolute correlation between the first instruments of two samples 0.093, between their errors 0.100 (bound 6/sqrt(n) = 0.134): **True**.
- pi = 0.4: first-stage R^2 of log x0 on its instrument, mean over 144 draws 0.1376 (min 0.0928, max 0.2010); pi^2/(pi^2+1) = 0.1379: **True**.
- pi = 0.6: first-stage R^2 of log x0 on its instrument, mean over 144 draws 0.2617 (min 0.2176, max 0.3187); pi^2/(pi^2+1) = 0.2647: **True**.
- pi = 1: first-stage R^2 of log x0 on its instrument, mean over 1296 draws 0.5002 (min 0.3674, max 0.6147); pi^2/(pi^2+1) = 0.5000: **True**.
