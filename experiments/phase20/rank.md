# Phase 20: the rank safeguard for discrete instruments (not pre-specified)

Written by `experiments/phase20_rank.py` with `symiv.rank_guard`. A candidate is not testable when the rank of its moment Jacobian at its fit ("effective parameters") is at least the rank of the instruments; it is then not reported as non-rejected, and a selected formula that is not testable gets the verdict "not testable". Having fewer effective parameters than moments is necessary for the test to have power and does not show that the form is identified.

## Schooling (Angrist–Krueger), candidates of the method

| Instrument set | Columns of the raw instrument matrix | Rank of the instruments | Candidates | Largest number of constants | Largest effective parameters | Not testable | Verdict saved | Verdict with the guard |
|---|---|---|---|---|---|---|---|---|
| 30 within-cohort QOB contrasts (AK Table V) | 31 | 31 | 15 | 3 | 3 | 0 | discordant | discordant (no candidate is removed, so the saved report is unchanged) |
| 3 overall QOB contrasts | 4 | 4 | 15 | 3 | 3 | 0 | rejected | rejected (no candidate is removed, so the saved report is unchanged) |

- 30 within-cohort QOB contrasts (AK Table V): the candidate with the fewest restrictions left has 28; candidates by effective parameters: 1 with 3, 2 with 8, 3 with 4; candidates whose effective parameters are fewer than their constants: 1.
- 3 overall QOB contrasts: the candidate with the fewest restrictions left has 1; candidates by effective parameters: 1 with 3, 2 with 9, 3 with 3; candidates whose effective parameters are fewer than their constants: 2.

## The demonstration of `phase5_discrete.py`: a wrong four-constant formula

Formula `0.5 + 0.5*sqrt(x0) + 0.5*x0 + 0.5*x0**2`, fitted to the noise-free moments of each law (20,000 draws, as in that script).

| Law | D4: rank of the instruments | effective parameters | testable | criterion at the fit | distance from the law | D1: rank | effective parameters | testable | criterion at the fit | distance |
|---|---|---|---|---|---|---|---|---|---|---|
| log | 4 | 4 | no | 2.4e-03 | 1.31 | 27 | 4 | yes | 3.4e-01 | 2.26 |
| power | 4 | 4 | no | 2.1e-33 | 0.12 | 27 | 4 | yes | 5.4e-03 | 0.19 |
| kink | 4 | 4 | no | 3.3e-33 | 0.15 | 27 | 4 | yes | 8.3e-04 | 0.16 |
| saturation | 4 | 4 | no | 5.1e-32 | 0.42 | 27 | 4 | yes | 6.4e-04 | 0.74 |

## The 60 saved runs of design D4 (four-point instrument, K = 4)

- Runs recomputed: 60 of 60. The recomputed unguarded verdict equals the saved one in 60 of 60.
- Candidates other than the selection: 1584; not testable: 280 (48 of 60 runs have at least one). Of the 954 that the unguarded report lists as non-rejected, 276 are not testable and are removed (48 runs); 0 of the removed candidates have the true form.
- Selected formula not testable: 0 of 60 runs.

| Verdict without the guard | Runs | With the guard: concordant | discordant | rejected | not testable | Selected formula is the true form (of the runs of the row) |
|---|---|---|---|---|---|---|
| concordant | 38 | 38 | 0 | 0 | 0 | 30 |
| discordant | 22 | 0 | 22 | 0 | 0 | 3 |
| rejected | 0 | 0 | 0 | 0 | 0 | 0 |

Verdicts that change: 0 of 60.

Concordant verdicts whose selected formula is the true form: 30 of 38 without the guard, 30 of 38 with it.

Candidates by constants and effective parameters (p, effective: count): (0, 0): 51, (1, 1): 421, (2, 1): 4, (2, 2): 306, (3, 2): 3, (3, 3): 408, (4, 2): 1, (4, 3): 18, (4, 4): 271, (5, 3): 1, (5, 4): 60, (5, 5): 27, (6, 4): 4, (6, 5): 1, (6, 6): 8.

Seconds per run: median 23, total 24.5 minutes.
