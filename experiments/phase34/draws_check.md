# Phase 34: the draws of the design

Written by `experiments/phase34.py --part check`. No search and no estimate: the samples are drawn and compared, together with the design samples of Phases 26, 27, 30 and 31 and the exploratory draws of Phases 33 and 34.

- Hashed seeds: 5373 of this phase (the design of Parts N and F, the trial and the exploratory draws) and 6956 of the design and trial units of Phases 26, 27, 30 and 31 and of the exploratory draws of Phase 33 (108); all distinct: **True**; seed texts in common: 0.
- Derived seeds (work and searches): 6681 of this phase and 19591 of Phases 26, 27, 30 and 31; all distinct: **True**. (The exploratory draws of Phase 33 used the work seeds 330000 + index, which are not derived seeds: every derived seed is at least 10,000,000.)
- Seed indices of this phase's design: [28, 29, 30, 31, 32, 33, 34, 35]; of the designs of Phases 26, 27, 30 and 31: [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27]; of their trials: [1990500, 1990530, 1990531]; of this phase's trial: [1990534]; of this phase's exploratory draws: [0, 1] (tag `phase34-exploratory-<form>`); of Phase 33's: [0, 1, 2, 3] (tag `phase33-explore`).
- No seed index of this phase's design was used by the design of an earlier phase, and its trial index by no earlier trial: **True**.
- Every sample has the size and the heteroskedasticity parameter of its unit (3240 of Part N, 1296 samples and fresh samples of Part F): **True**.
- regressors X: 4536 distinct arrays among 4536 samples of this phase: **True**.
- instruments Z: 4536 distinct arrays among 4536 samples of this phase: **True**.
- first-stage shocks v: 4536 distinct arrays among 4536 samples of this phase: **True**.
- structural errors: 4536 distinct arrays among 4536 samples of this phase: **True**.
- Arrays in common with the 7686 earlier samples regenerated here (3888 of phase26, 864 of phase27, 1584 of phase30, 432 of phase31, 108 of phase33, 810 of phase34 exploratory): X 0, Z 0, v 0, errors 0: **True**.
- n = 500: 1080 samples; largest absolute correlation between the first instruments of two samples 0.228, between their errors 0.217 (bound 7/sqrt(n) = 0.313): **True**.
- n = 1,000: 2376 samples; largest absolute correlation between the first instruments of two samples 0.171, between their errors 0.176 (bound 7/sqrt(n) = 0.221): **True**.
- n = 2,000: 1080 samples; largest absolute correlation between the first instruments of two samples 0.111, between their errors 0.121 (bound 7/sqrt(n) = 0.157): **True**.
- First-stage R^2 of log x0 on its instrument, mean over 4536 draws 0.5004 (min 0.3919, max 0.5939); pi^2/(pi^2+1) = 0.5000: **True**.
- `hom` (1080 draws): slope of ln|e| on zbar, mean 0.0002 (het = 0); correlation of e with zbar, mean +0.0013: **True**.
- `het25` (1080 draws): slope of ln|e| on zbar, mean 0.2514 (het = 0.25); correlation of e with zbar, mean +0.0003: **True**.
- `het50` (1080 draws): slope of ln|e| on zbar, mean 0.5007 (het = 0.5); correlation of e with zbar, mean +0.0014: **True**.
- `even` (648 draws): slope of ln|e| on the log of the factor of the form, mean 0.9986 (1 by construction); correlation of e with zbar, mean -0.0017; slope of ln|e| on zbar, mean +0.0005 (0: the variance is even in zbar): **True**.
- `sign` (648 draws): slope of ln|e| on the log of the factor of the form, mean 0.9990 (1 by construction); correlation of e with zbar, mean -0.0003; correlation of e sign(zbar) with the sum of the first-stage shocks, mean 0.7890 (the confounding changes sign with zbar): **True**.
