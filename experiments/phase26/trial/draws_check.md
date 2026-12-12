# Phase 26: the draws of the trial

Written by `experiments/phase26.py --part check`. No search and no estimate: the samples are drawn and compared.

- Hashed seeds of the samples and fresh samples: 42, distinct: True. Derived seeds (work and searches): 147, distinct: True: **True**.
- regressors X: 42 distinct arrays among 42 samples (samples and fresh samples): **True**.
- instruments Z: 42 distinct arrays among 42 samples (samples and fresh samples): **True**.
- first-stage shocks v: 42 distinct arrays among 42 samples (samples and fresh samples): **True**.
- structural errors u: 42 distinct arrays among 42 samples (samples and fresh samples): **True**.
- n = 250: 18 samples; largest absolute correlation between the first instruments of two samples 0.172, between their errors 0.209 (bound 6/sqrt(n) = 0.379): **True**.
- n = 1,000: 6 samples; largest absolute correlation between the first instruments of two samples 0.087, between their errors 0.043 (bound 6/sqrt(n) = 0.190): **True**.
- n = 4,000: 18 samples; largest absolute correlation between the first instruments of two samples 0.048, between their errors 0.050 (bound 6/sqrt(n) = 0.095): **True**.
