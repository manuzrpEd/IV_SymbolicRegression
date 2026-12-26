# Phase 43, scoping note: a production-function test bed

Scoping only. Nothing here is a design, a specification or evidence for the paper. Numbers: `scope_numbers.json`
(`phase43_scope.py --part signal`) and `scope_smoke.jsonl` (`--part smoke`, the frozen procedure once per data set, no
searches, no intervals: trial evidence only).

## 1. Data found

| Data | Where | Terms | Size | Variables | Real? |
|---|---|---|---|---|---|
| `chilean`, R package prodest 1.0.2 | CRAN | GPL-3 (package) | 2,544 rows, 497 firms, 1996-2006 | log value added, log capital, log skilled and unskilled labour, log materials, log investment | "Sectoral subsample" of the Chilean ENIA; sector and sampling not stated by the package |
| `colombian`, R package gnrprod 1.1.2 | CRAN | GPL-3 (package) | 6,187 rows, 912 plants, 1981-1991 | log real gross output, log labour, log real capital, log real intermediates, intermediate share | Food products (ISIC 311), from Gandhi, Navarro and Rivers (2020) |
| `estprod_data`, R package estprod | CRAN | - | 10,000 rows | - | Simulated ("randomly generated"): not usable |
| NBER-CES Manufacturing Industry Database | nber.org | free with citation; no redistribution without permission | 1958-2018, industries (not plants) | shipments, employment, capital, materials cost, investment, price deflators | Real, industry level. Not downloaded; the variable list was read from a search result, not from the documentation |

Both downloaded sets need no registration (`data/production/README.md`). Not checked: the replication packages of
Ackerberg, Caves and Frazer (2015) and of Levinsohn and Petrin (2003), the Stata example data, Penn World Table.
Neither downloaded set has input prices.

## 2. Does production fit the condition of the paper?

Not as the literature models it. The paper needs E[error | x, z] = g(v), v the residual of x on a continuous
instrument that is excluded from the equation. In a production function the error is productivity plus noise;
productivity is persistent and firms choose inputs knowing it. Then:

- **Lagged inputs are not valid instruments.** Last year's inputs were chosen knowing last year's productivity, which
  predicts this year's. In the data the residual of a translog fit has a first-order autocorrelation of 0.87 (Chile) and
  0.58 (Colombia), so the persistence is there.
- **The proxy-variable approach (Olley-Pakes, Levinsohn-Petrin, Ackerberg-Caves-Frazer) is a different condition.** It
  writes productivity as a function of observed choices (investment or materials, with capital), not of a first-stage
  residual, and identifies through the timing of input choices and the Markov process of productivity. It is not a special
  case of the additive control function in v.
- **What would fit:** input prices or other cost shifters that vary across firms, as instruments. The two downloaded
  sets have none. The NBER-CES database has price deflators by industry, which could be tried at the industry level; not
  examined here.

So an *application* to these data with lagged inputs as instruments would rest on an exclusion restriction that the
field does not accept. It could be shown only as an illustration, with that said.

## 3. Signal (formulation: log output on inputs, lagged inputs as instruments, firms as clusters)

| | Chile, value added on K, L | Colombia, gross output on K, L, M |
|---|---|---|
| rows with a lag / firms | 1,944 / 401 | 5,244 / 829 |
| first-stage R2 (own lag) | K 0.92, L 0.86 | K 0.97, L 0.92, M 0.94 |
| sd of the first-stage residual (logs) | 0.58, 0.34 | 0.32, 0.36, 0.46 |
| translog with control columns: sd of the function / sd of the residual | 1.31 / 0.68 | 1.86 / 0.21 |
| R2: Cobb-Douglas, translog | 0.74, 0.79 | 0.984, 0.987 |
| BIC: translog below Cobb-Douglas by | 340 | 1,001 |
| CES in logs (two inputs) | BIC 25 above translog; rho 0.4, share at the edge of the grid | - |
| sd of the control function / sd of the error | 0.08 / 0.68 | 0.025 / 0.21 |

The signal is strong (the function varies two to nine times as much as the error, against less than one in the
household data), the forms are told apart by BIC by hundreds, and the endogeneity that this formulation sees is small
(as in the household calibrations).

## 4. Smoke test of the frozen procedure (one run each; trial evidence only)

| | Chile (n = 1,944, d = 2) | Colombia (2,002 rows of 316 plants, d = 3) |
|---|---|---|
| seconds, one thread, no intervals | 34 | 97 |
| tuning of the first step | 8 pieces, order 2 | 6 pieces, order 1 |
| check of the condition | p = 0.36 | p = 0.46 |
| forms that pass among the five best | 1: the translog | 1: the translog |
| what D reports | the translog alone | the translog alone |
| the interaction polynomial by BIC | degree 3 | degree 2 = the translog: identical to D |
| returns to scale at the medians: D, cv spline, richer spline, 2SLS translog | 1.08, 1.26, 1.50, 1.06 | 1.02, 0.99, 0.94, 1.02 |

In both, the procedure returns the textbook translog and nothing else passes. On the Colombian sample D and the
polynomial with interactions are the same function. This is the outcome "the translog simply wins".

## 5. Recommendation

**Application on these data: no.** The instruments are not credible (section 2), and the procedure reports the translog,
which a practitioner fits anyway.

**A Monte Carlo calibrated to these data: possible, and it is the high-signal test bed the household survey is not; but
the smoke tests predict a tie with the interaction polynomial whenever the truth is a translog-like surface.** It would
pay only if the truths include closed forms that a low-degree polynomial in logs approximates badly over the wide range
of inputs here (sd of log capital 2.0): CES with an elasticity of substitution far from one, a nested CES in three
inputs, a form with a fixed cost or a saturation. A design in ten lines, if it is run:

1. Colombia, d = 3 (K, L, M), and Chile, d = 2; inputs and first stages of the data; the control-function condition
   imposed by construction (first-stage residuals and errors drawn jointly), as in the calibrated studies.
2. n = 2,000 and 5,000; errors with the sd of the data (0.21, 0.68) and one cell with the sd doubled.
3. Truths fitted to the data: Cobb-Douglas, translog, CES and nested CES (fitted elasticities, and one set with the
   elasticity of substitution fixed at 0.3), a tensor-spline fit, a radial-basis fit; none drawn from the grammar.
4. Estimators and intervals of Phase 42 unchanged (D and I; cv spline with tuning repeated; polynomial with interactions;
   templates by BIC; post-lasso; OLS and 2SLS translog).
5. Functionals: output elasticities, returns to scale, the elasticity of substitution at the medians.
6. 200 replications a cell with intervals; searches (deterministic) in 40.
7. Budget: 97 s a replication without intervals at d = 3, n = 2,000; with 99 resamples about three times that of the
   household design: of the order of 60 to 80 hours with three workers for about 14 cells. Not measured with intervals.
8. Expectations written from trials outside the design, with predicted ties under translog and Cobb-Douglas.

Risks: (a) a tie with the polynomial under every fitted truth, because the fitted CES is itself close to a translog
over this range (the CES fit on Chile is 25 BIC points worse than the translog and sits at the edge of its grid);
(b) a gain only under the CES truths, which are templates of the procedure: the same objection as before (gains on its
own list), though CES is the field's own textbook form and not a draw of ours; (c) the calibrated control function is
tiny, so the study again says little about endogeneity unless a cell scales it up.

What the paper could claim: if D beats the interaction polynomial under CES-type truths and ties elsewhere, "with a
strong signal and a textbook form that is not a polynomial in logs, the tested average recovers it and a polynomial
does not, at no cost when the polynomial is right". If it ties everywhere, the multi-regressor claim is not supported by
a calibrated design and the paper should be the narrower one (the corrected tests and a mixed finding).

**Other data.** The orange-juice data (already in `data/`) have one endogenous regressor (price), and the earlier
phases of this project found every product weakly identified there: not better. No public data set with two endogenous
regressors and two continuous excluded instruments was found in this scoping; the NBER-CES industry panel with input
price deflators is the one lead not examined.
