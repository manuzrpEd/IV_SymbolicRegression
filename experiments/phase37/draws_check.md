# Phase 37: the draws of the design

Written by `experiments/phase37.py --part check`; no search and no estimate.

- Distinct arrays among 1944 samples and fresh samples: X 1944, Z 1944, v 1944, u 1944: **True**.
- n = 500: largest absolute correlation between two samples, first instrument 0.208, error 0.181 (bound 0.291): **True**.
- n = 1,000: largest absolute correlation between two samples, first instrument 0.160, error 0.166 (bound 0.206): **True**.
- n = 2,000: largest absolute correlation between two samples, first instrument 0.101, error 0.118 (bound 0.145): **True**.
- cell base500: t ratios over 324 draws of the mean of u sign(z) and u (z^2 - 1): 0.44, 1.14: **True**; first-stage R^2 of log x0 on a cubic in its instrument, mean 0.504.
- cell base1000: t ratios over 324 draws of the mean of u sign(z) and u (z^2 - 1): 1.12, 0.30: **True**; first-stage R^2 of log x0 on a cubic in its instrument, mean 0.501.
- cell base2000: t ratios over 324 draws of the mean of u sign(z) and u (z^2 - 1): 1.08, 0.48: **True**; first-stage R^2 of log x0 on a cubic in its instrument, mean 0.502.
- cell weak: t ratios over 324 draws of the mean of u sign(z) and u (z^2 - 1): 0.86, 0.41: **True**; first-stage R^2 of log x0 on a cubic in its instrument, mean 0.140.
- cell skew: t ratios over 324 draws of the mean of u sign(z) and u (z^2 - 1): 1.74, 1.23: **True**; first-stage R^2 of log x0 on a cubic in its instrument, mean 0.485.
- cell hfs: t ratios over 324 draws of the mean of u sign(z) and u (z^2 - 1): 1.37, 0.64: **True**; first-stage R^2 of log x0 on a cubic in its instrument, mean 0.502.
