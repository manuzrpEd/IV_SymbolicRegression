# Phase 12: what the result decides

Written while the searches were running, before any result of Phase 12 had been read (the first analysis of the
runs was started after this file was committed).

The paper reports one method. Which candidate set that method uses is decided by Phase 12, by this rule:

1. The method is arm (c), the plain front with the templates, unless arm (a), the four sources pooled, recovers the
   form in more one-regressor runs of Phase 12 than (c) and the paired exact test of the difference has p < 0.05.
   In that case the method remains arm (a).
2. For the two-regressor law, where there are no templates and no library path, (c) is the plain front and (a) is
   the plain front with the distilled front; the same rule applies to those runs separately.
3. The headline Monte Carlo tables of the paper are then the Phase 12 runs of the method so decided. The 1,560 runs
   of Phase 9, on which the comparison of candidate sets was first seen, are reported as the experiments on which
   the method was developed.
4. If the method changes to (c), the selections of the applications are made again from the saved searches with the
   candidates of (c), and both selections are reported.

Whatever the outcome, every arm's recovery and function error is reported for every group of runs, as listed in
`phase12.py` and computed by `phase12_report.py`.

## Outcome (added after the results)

One regressor (688 runs): arm (c) recovers the form in 253 runs and arm (a) in 242; 59 runs are recovered by (c)
only and 48 by (a) only (exact two-sided p = 0.33). By rule 1 the method is arm (c), the plain front with the
templates. Two regressors (60 runs): the plain front recovers 39 and the plain front with the distilled front 38;
by rule 2 the method is the plain front. By rule 4 the applications are selected again with the candidates of (c)
(`phase12_apps.py`) and both selections are reported.

The equality over all runs is the sum of two opposite differences, each significant: on the laws of the menu (c)
recovers 198 of 320 runs and (a) 152; off the menu (a) recovers 90 of 368 and (c) 55 (random laws: 60 and 16 of
288). The paper reports both sets in every table of the confirmatory section.
