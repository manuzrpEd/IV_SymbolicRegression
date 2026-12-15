# Phase 26: the draws of the design

Written by `experiments/phase26.py --part check`. No search and no estimate: the samples are drawn and compared.

- Hashed seeds of the samples and fresh samples: 3888, distinct: True. Derived seeds (work and searches): 13608, distinct: True: **True**.
- regressors X: 3888 distinct arrays among 3888 samples (samples and fresh samples): **True**.
- instruments Z: 3888 distinct arrays among 3888 samples (samples and fresh samples): **True**.
- first-stage shocks v: 3888 distinct arrays among 3888 samples (samples and fresh samples): **True**.
- structural errors u: 3888 distinct arrays among 3888 samples (samples and fresh samples): **True**.
- n = 250: 648 samples; largest absolute correlation between the first instruments of two samples 0.296, between their errors 0.273 (bound 6/sqrt(n) = 0.379): **True**.
- n = 500: 648 samples; largest absolute correlation between the first instruments of two samples 0.198, between their errors 0.203 (bound 6/sqrt(n) = 0.268): **True**.
- n = 1,000: 1296 samples; largest absolute correlation between the first instruments of two samples 0.152, between their errors 0.149 (bound 6/sqrt(n) = 0.190): **True**.
- n = 2,000: 648 samples; largest absolute correlation between the first instruments of two samples 0.107, between their errors 0.101 (bound 6/sqrt(n) = 0.134): **True**.
- n = 4,000: 648 samples; largest absolute correlation between the first instruments of two samples 0.074, between their errors 0.074 (bound 6/sqrt(n) = 0.095): **True**.
