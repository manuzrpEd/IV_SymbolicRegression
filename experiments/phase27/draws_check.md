# Phase 27: the draws of the design

Written by `experiments/phase27.py --part check`. No search and no estimate: the samples are drawn and compared, together with the samples of the Phase 26 cell that is the point pi = 1 of the curve.

- Hashed seeds: 864 of this phase and 216 of the point pi = 1, distinct: True. Derived seeds (work and searches): 1728, distinct: True: **True**.
- regressors X: 1080 distinct arrays among 1080 samples (samples and fresh samples): **True**.
- instruments Z: 1080 distinct arrays among 1080 samples (samples and fresh samples): **True**.
- first-stage shocks v: 1080 distinct arrays among 1080 samples (samples and fresh samples): **True**.
- structural errors u: 1080 distinct arrays among 1080 samples (samples and fresh samples): **True**.
- 1080 samples of n = 1,000: largest absolute correlation between the first instruments of two samples 0.149, between their errors 0.141 (bound 6/sqrt(n) = 0.190): **True**.
- pi = 0.15: first-stage R^2 of log x0 on its instrument, mean over 216 draws 0.0238 (min 0.0046, max 0.0499); pi^2/(pi^2+1) = 0.0220: **True**.
- pi = 0.25: first-stage R^2 of log x0 on its instrument, mean over 216 draws 0.0588 (min 0.0248, max 0.1146); pi^2/(pi^2+1) = 0.0588: **True**.
- pi = 0.4: first-stage R^2 of log x0 on its instrument, mean over 216 draws 0.1408 (min 0.0807, max 0.1930); pi^2/(pi^2+1) = 0.1379: **True**.
- pi = 0.6: first-stage R^2 of log x0 on its instrument, mean over 216 draws 0.2662 (min 0.1895, max 0.3405); pi^2/(pi^2+1) = 0.2647: **True**.
- pi = 1: first-stage R^2 of log x0 on its instrument, mean over 216 draws 0.5010 (min 0.4472, max 0.5597); pi^2/(pi^2+1) = 0.5000: **True**.
