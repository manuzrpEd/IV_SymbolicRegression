# Phase 6: the Angrist–Krueger (1991) stress test

329,509 men born 1930–39 (1980 census, the Mastering 'Metrics extract). Log weekly wage demeaned within year of birth; x = years of schooling + 1; instruments: quarter-of-birth contrasts. Candidates: plain PySR on a 30,000-observation subsample, PySR distilled from the sieve-2SLS curve, the library path; selection on all observations; the identification report on a 50,000-observation subsample.

## 30 within-cohort QOB contrasts (AK Table V): K = 31

- First-stage F = 4.9. Linear return: OLS 0.071, 2SLS 0.089 (AK: about 0.07 and 0.09).
- Sieve-2SLS curve (J = 5): f(8) = -0.59, f(12) = -0.02, f(16) = 0.38.
- Plain PySR's own pick: `log(0.075103337178385667*x0)`; implied return per year at 9 / 13 / 17 years: 0.100 / 0.071 / 0.056.
- Pooled + MMSC-BIC: `log(0.0751572002334611*x0)`. Pooled + BIC + structure: `log(0.0751572002334611*x0)`; return at 9 / 13 / 17 years: 0.100 / 0.071 / 0.056.
- Linear form, return per year: 0.110; Wald 95% [0.061, 0.159]; AR 95% [-0.013, 0.443].
- **Identification report: weakly identified.** 21 of 27 other candidates are not rejected; the farthest is 1.17 sd from the selected formula. AR/Wald width ratios: 1.7.
  - not rejected (S = 19.2 <= 45.0), 1.17 sd away: -0.00542674668636471*x0**2 + 0.771470341914834*log(x0)**2 - 4.93349546758973 - 5.039890994742
  - not rejected (S = 19.8 <= 45.0), 1.03 sd away: -0.00492228799741732*x0**2 + 0.697544331420533*log(x0)**2 - 4.34994933555994 + 7.631844346552
  - not rejected (S = 19.8 <= 45.0), 1.03 sd away: -0.0109172495757027*x0**2 + 2.82758425397832*log(x0)**2 - 9.24064530515849*log(x0) + 6.943129
  - not rejected (S = 22.5 <= 45.0), 0.94 sd away: -0.00249806770265698*x0**2 + 0.393962838693407*log(x0)**2 - 2.18024903544386 + 10.0*exp(-x0)

## 3 overall QOB contrasts: K = 4

- First-stage F = 34.0. Linear return: OLS 0.071, 2SLS 0.103 (AK: about 0.07 and 0.09).
- Sieve-2SLS curve (J = 4): f(8) = -0.16, f(12) = -1.15, f(16) = 1.38.
- Plain PySR's own pick: `log(x0) - 2.588574000866286`; implied return per year at 9 / 13 / 17 years: 0.100 / 0.071 / 0.056.
- Pooled + MMSC-BIC: `log(x0) - 2.58820778031605`. Pooled + BIC + structure: `0.000241390843832326`; return at 9 / 13 / 17 years: 0.000 / 0.000 / 0.000.
- Linear form, return per year: 0.107; Wald 95% [0.033, 0.181]; AR 95% [-0.009, 0.261].
- **Identification report: rejected.** 16 of 21 other candidates are not rejected; the farthest is 4.71 sd from the selected formula. AR/Wald width ratios: .
  - the selected formula fails the moment conditions (S = 9.6 > 9.5)
  - not rejected (S = 0.0 <= 9.5), 4.71 sd away: (2.15143145134254 - 9.99607805792923/(x0 - 1.60775205411511))*(0.524991966491667*x0 - 7.5769220
  - not rejected (S = 1.0 <= 9.5), 4.57 sd away: 0.00387201188256661*x0**2 - 0.766034304380141 - 10.0*exp(-x0)
  - not rejected (S = 1.5 <= 9.5), 4.48 sd away: 0.102879893261122*x0 - 1.4165862197552

