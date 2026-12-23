# Phase 38: the draws of the design

Written by `experiments/phase38.py --part check`; no search and no estimate.

- Distinct arrays among 1584 samples and fresh samples: X 1584, Z 1584, v 1584, u 1584: **True**.
- largest absolute correlation between two samples, first instrument 0.157, error 0.156 (bound 0.206): **True**.
- cell base: t ratios over 288 draws of the mean of u sign(z) and u (z^2 - 1): 0.85, 1.18: **True**; first-stage R^2 of log x0 on a cubic in its instrument, mean 0.501.
- cell noisy: t ratios over 288 draws of the mean of u sign(z) and u (z^2 - 1): 1.85, 1.14: **True**; first-stage R^2 of log x0 on a cubic in its instrument, mean 0.501.
- cell weak: t ratios over 216 draws of the mean of u sign(z) and u (z^2 - 1): 0.32, 0.23: **True**; first-stage R^2 of log x0 on a cubic in its instrument, mean 0.041.
- cell hfs2: t ratios over 216 draws of the mean of u sign(z) and u (z^2 - 1): 0.13, 0.46: **True**; first-stage R^2 of log x0 on a cubic in its instrument, mean 0.501.
- cell hfs5: t ratios over 216 draws of the mean of u sign(z) and u (z^2 - 1): 0.39, 1.81: **True**; first-stage R^2 of log x0 on a cubic in its instrument, mean 0.508.
- cell zdep: t ratios over 216 draws of the mean of u sign(z) and u (z^2 - 1): 0.24, 0.15: **True**; first-stage R^2 of log x0 on a cubic in its instrument, mean 0.501.
- cell inter: t ratios over 144 draws of the mean of u sign(z) and u (z^2 - 1): 2.93, 0.94: **True**; first-stage R^2 of log x0 on a cubic in its instrument, mean 0.505.
