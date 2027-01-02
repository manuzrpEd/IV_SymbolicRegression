# Replication guide

Symbolic regression under endogeneity: formula search scored by instrumental-variable moment conditions.
This document is written for referees, data editors and anyone who wants to re-run the computations behind
[README.md](README.md) §12 and [THEORY.md](THEORY.md) §7. It states where every number comes from, what is needed
to recompute it, how long that takes, and which parts reproduce exactly and which only in distribution.

Everything reported was produced by the scripts in this repository on one laptop (§3.2): the searches of Phases 2
to 7 between 2026-09-30 and 2026-10-02, and the searches of Phase 8 and every analysis downstream of the Phase 4, 6
and 7 searches on 2026-12-03 and 2026-12-04, when the selection statistic was changed to the pilot robust weight
(README §6.3, §12.7); Phases 9 to 11 between 2026-12-04 and 2026-12-06; and Phase 12, the confirmatory evaluation
(README §12.11), on 2026-12-06, when the recovery check was also corrected (§3.3, the row on Phases 9 and 11) and the
two analyses that use it for the held-out laws were recomputed; Phase 13, thirteen further analyses of the runs of
Phase 12 (README §12.12), on 2026-12-06 and 2026-12-07; Phase 14, a second evaluation specified before its data
were drawn (README §12.13), on 2026-12-07; Phase 15, a third evaluation specified before its data were drawn,
of the report amended with a reduced-form check (README §12.14), on 2026-12-07 and 2026-12-08; and Phase 16, a
fourth evaluation specified before its data were drawn, of the amended report at a larger sample size and with an
instrument of intermediate strength (README §12.15), on 2026-12-08; and Phase 17, a fifth evaluation specified before its data were drawn, of the amended report on thirty-two new laws against four other estimates, with a study of the size of the report's test, a study of the sensitivity to three tuning constants and the functionals of an Engel curve on ENIGH 2022 (README §12.16), on 2026-12-08 and 2026-12-09; Phase 18, a sixth evaluation specified before its data were drawn, of the final procedure (three searches pooled with the templates, with the amended verdict) against its simpler competitors on thirty-two laws that no earlier phase used (README §12.17), between 2026-12-09 and 2026-12-11; Phase 19, three numerical audits of the report on 216 runs of Phase 17 with a study of the size and the power of three statistics (README §12.18), on 2026-12-09 and 2026-12-10; Phase 20, the robustness analyses of the applications (README §12.19), on 2026-12-09 and 2026-12-10; Phase 21, a re-analysis of the records of the five earlier evaluations (README §12.20), on 2026-12-09; Phase 22, the recomputation of the reduced-form check with a numerically stable version on the saved records that use it (README §12.21), on 2026-12-09, and on the records of Phase 18 on 2026-12-11; Phase 24, a replication of the sixth evaluation on samples that share no draws, specified before its data were drawn (README §12.22), on 2026-12-11 and 2026-12-12; Phase 25, development trials for the evaluations with several regressors, on trial seeds and not specified in advance (README §11), on 2026-12-11 and 2026-12-12; Phase 26, an evaluation over the number of regressors and the sample size, specified before its data were drawn (README §12.23), from 2026-12-12 to 2026-12-15; Phase 27, an evaluation over the strength of the instruments at two regressors, specified before its data were drawn (README §12.24), on 2026-12-15; Phase 28, the Engel curves with two regressors on ENIGH 2022, specified before its run (README §12.25), on 2026-12-13 and 2026-12-14; Phase 29, the records of every candidate of Phases 26 and 27 with its error and an exploration of selection rules on them, not specified in advance (README §12.26), on 2026-12-15; Phase 30, a test on new samples of the selection rule and the verdict that the exploration led to, specified before its samples were drawn (README §12.27), on 2026-12-15 and 2026-12-16; and Phase 31, a second test of that rule, specified before its samples were drawn, on new samples of the heteroskedastic cell, where the control-function condition fails (README §12.28), on 2026-12-17; and Phase 32, the same rule applied after the fact, with nothing specified in advance, to the saved candidates of Phase 28 (README §12.29), on 2026-12-18; Phase 33, an exploration on used samples, not specified in advance, of which estimate to report where the verdict of that rule is not positive (README §12.30), on 2026-12-18; and Phase 34, a test on new samples, specified before they were drawn, of what that exploration led to, the control-function regression extended with products of first-stage residuals and instruments and reported behind a test of the control-function condition (README §12.31), on 2026-12-18 and 2026-12-19; and Phase 35, that extended first step applied after the fact, with nothing specified in advance and in a form adapted to an exogenous regressor, to the runs of Phase 28, with a calibration of its test where the control-function condition holds (README §12.32), on 2026-12-19; and Phase 36, explorations on used samples, with nothing specified in advance, of rules that try the listed forms before the searches, of the strength of the instruments in conventional units and of intervals for an elasticity after the selection of a form (README §12.33), on 2026-12-19, and its last part, a procedure built on the control function (F, `symiv.formula_cf.fit_formula`), rehearsed on used samples and applied after the fact to the Engel curves of Phase 28 (README §12.33), on 2026-12-19 and 2026-12-20; Phase 37, the evaluation of that procedure on 54 new laws in six designs, specified before its samples were drawn (README §12.34), from 2026-12-20 to 2026-12-21; and Phase 38, a second evaluation, of that procedure with a check of its condition on 72 new laws in seven designs, specified before its samples were drawn (README §12.35), from 2026-12-21 to 2026-12-23. Every result file is committed under `experiments/phase*/`, and none was edited by hand: the
summaries are written by the report scripts from the run records, and README §12 quotes those summaries.

The paper is in four documents. `paper/main.tex` (the paper: the procedure, the tests at fixed forms of Phase 40, the study with two regressors calibrated to a household survey and the applications of Phase 42, the study calibrated to three household samples of Phase 41 and the two simulation studies of Phases 37 and 38) and
`paper/supplement.tex` (its supplement, whose sections and tables are numbered with an S) are the current paper.
`paper/record.tex` (the record of the earlier evaluations) and `paper/record-supplement.tex` (its supplement,
numbered with an S) are the working paper of 19 December 2026 that preceded it, unchanged but for the title page;
they report Phases 2 to 36 except the last part of Phase 36, the procedure built on the control function. Section, table, figure and result numbers "of the record" below are numbers of the
record, and those "of the paper" are numbers of the current paper. §5.8 says how to build the four, §6.1 maps
every table and figure of all four to the script and file that produce it, and §6.2 gives the correspondence between
the numbers of the results of the record and the names used in THEORY.md and the Lean files.

**Which selection rule each phase uses.** Phases 4 to 8 select with the defaults of `symiv.selection`
(`WEIGHT = "robust"`, `STRUCTURE = 0.5`): Hansen's J with one heteroskedasticity-robust weight from a pilot
sieve-2SLS fit, shared by all candidates, plus the BIC penalty and the structure term, with the other rules computed
for comparison. Phases 2 and 3 were run with the earlier rule, the two-step statistic (a weight per candidate) with
BIC and no structure term, and did not save their candidate fronts; their scripts pin that
rule so that a rerun reproduces their tables: `OLD_RULE = dict(weight=None, structure=0.0)` near the top of
`experiments/phase2.py` and `experiments/phase3.py`, passed to `select_mmsc(..., **OLD_RULE)` and
`distill(..., selection=OLD_RULE)`. Phases 9 to 12 use the defaults as well. What changes in Phase 12 is the
candidate set, not the rule: by the rule of `experiments/phase12/DECISION.md`, written before its results, the
method is the Pareto front of the plain search with the eleven templates (the plain front alone with two or more
regressors), and the four sources pooled in Phases 9 to 11 (plain front, distilled front, library path, templates)
are reported next to it. The identification report of the code prints the verdicts `identified`, `weakly
identified` and `rejected`; the record and the summaries (`*.md`) of Phases 12 to 22 and 24 call them concordant, discordant
and rejected, and the run records keep the names of the code (§7). The summaries of Phases 18 to 22 and 24 also say that
the amended verdict is positive (the report is concordant and the control-function deviation is at most 0.10) or
withheld (anything else). The summaries of Phases 26 to 28 keep the names of the code, as their specifications do;
in Phases 26 and 27 a verdict is positive when it is the amended verdict for one regressor and `identified` for more.
Phase 30 runs the procedure of Phase 26 with its rule and computes, from the same refitted candidates, a second
selection, verdict and reported estimate, which its summary calls S2, V2 and R2 and the record the distance
selection, the distance verdict and the reported estimate (`symiv.selection2`): S2 minimizes the criterion of Phase
26 plus 50 ln(n) times the squared distance of the fitted formula from the control-function first step, V2 is
positive when J of that formula is at most the 0.95 quantile of chi-square(K − p) and the distance is at most 0.1,
and R2 is that formula where V2 is positive and the first-step spline elsewhere. "Original" in its summary is the
rule of Phases 26 and 27. Phase 31 computes the same S2, V2 and R2, with the same code and constants, on its own
samples, and Phase 32 on the candidates saved by Phase 28, with the J of those runs (a weight clustered by primary
sampling unit). Phase 34 computes S2, V2 and R2 in the same way and adds a third reported estimate, R3
(`symiv.extcf`), which changes no selection and no verdict on a formula: R3 is the S2 formula where V2 is positive;
where V2 is not positive it is the extended control function (the summaries' x2: the control-function regression of
the first step with the products v_j z_k and v_j (z_k² − 1) of first-stage residuals and instruments among its
controls) if the test LM2 of those products rejects at a p-value below 0.0001, and the first-step spline if it does
not. Its summary also records Q4, which applies the distance rule to x2 where LM2 rejects and is not the rule under
test. Phase 33, the exploration that led to R3, scores some twenty candidate rules for the reported estimate on used
samples; its names for them are in `phase33/exploratory.md`. Phase 35 runs no search and no selection: on the 24
runs of Phase 28 it computes LM2 and x2 in a form adapted to the exogenous regressor of that application
(`fit_extended_exog` in `experiments/phase35_enigh2_extcf.py`: the first-stage residual of the endogenous regressor
only, 4 products and 4 degrees of freedom; it is not `symiv.extcf` and was not tested by Phase 34) and R3 by
`symiv.extcf.report3`, unchanged, with the S2 and V2 recorded by Phase 32; its summaries say "adapted" throughout. Phase 36 runs no search and
changes no default: it applies the criterion of P to subsets of the candidates recorded in Phases 29, 30, 31 and 34,
behind gates on the J test and on the distance from the first step, computes S2, V2 and R2 with the constants of
`symiv.selection2` on the saved candidates of Phases 17, 18 and 24, and for its intervals selects by the criterion of
P among the library and the templates on one half of a sample; the names of its rules are in the docstring of
`experiments/phase36_listfirst.py`. The last part of Phase 36 builds another procedure, F
(`symiv.formula_cf.fit_formula`): every candidate (the library forms and templates of P and the fronts of its three
searches) is estimated by nonlinear least squares beside the control spline of the first-stage residuals, the formula
with the smallest BIC is selected, and it is reported unless its lack-of-fit test against the spline or its J test of
the moments of the instruments (`symiv.lackfit`) rejects at 5%; otherwise the spline is reported. Its elasticity
intervals are a bootstrap that repeats the selection among five forms (`symiv.formula_boot`). Phase 37 evaluates F;
it also runs P with its searches by the code of Phase 26 and computes S2, V2 and R2 from its candidate records as
Phase 30 does, as comparisons, with L (F with the listed candidates only), the true form estimated as in F, the
baselines of Phase 26 and the adaptive sieve (`symiv.baselines.adaptive_npiv`). Its summaries call F "the
procedure", L "the procedure, lists only", P "the GMM selection" and R2 "the distance rule"; the paper describes
them in words and uses no letters for them.
Phase 38 evaluates F3, the procedure with a check of its condition: the formula of F where F reports one; elsewhere P if the J test of the instruments' moments at the control-function spline (`symiv.cfcheck.spline_j`) rejects at 5% and P's own J test does not reject at 25%; and the spline otherwise. Phase 39 applies F3 to data with one regressor and one instrument.
Phase 13 changes neither the rule nor the candidates: it analyses the 688 one-regressor runs of Phase 12 with the
method as Phase 12 fixed it (two steps also compute for the pool what Phase 12 computed for the method only), and
only one of its steps (`phase13_reruns.py`) runs new searches.
Phase 14 applies the same method, unchanged, with one plain search per run, to laws, settings and seeds that no
earlier phase used; its specification is the docstring of `experiments/phase14.py`, committed with
`experiments/phase14/laws.json` before its first search (commit `a5fb469`).
Phase 15 applies the same selection and the same report, with one plain search per run, to further new laws and
seeds, and amends the verdict: a run is concordant if the report says so and the control-function deviation of the
selected formula (`symiv.reduced_form.control_function_deviation`) is at most 0.10. The check, its spline
dimensions and the threshold were chosen on the saved runs of Phases 12 and 14 (`experiments/phase15_exploration.py`,
an exploration and not evidence); the specification is the docstring of `experiments/phase15.py`, committed with
`experiments/phase15/laws.json` and `src/symiv/reduced_form.py` before its first search (commit `a31acce`), and the
records and the report were committed in `064c39c`.
Phase 16 applies the method, the check and the amended verdict of Phase 15, unchanged, with one plain search per
run, to new samples of the sixteen laws of Phase 15 (`experiments/phase15/laws.json`; no law is added): D1 at
n = 8,000, D1 with a heteroskedastic error at n = 8,000, and D1 with the first-stage coefficient 0.3 at n = 2,000
and at n = 8,000, on seeds that no earlier phase used. Its specification is the docstring of
`experiments/phase16.py`, committed before its first search (commit `50135b9`), and the records and the report were
committed in `8288f32`.
Phase 17 applies the method, the check and the amended verdict of Phase 15, unchanged, to thirty-two new laws
outside the formula class, drawn once with a seeded generator and no screening (`experiments/phase17/laws.json`),
and to the four textbook laws, in seven cells on seeds that no earlier phase used: D1, D9, D7, D8, D1 with a
heteroskedastic error and D2 at n = 2,000, and D1 at n = 8,000. Every run has one plain search; the runs of one
cell on the laws outside the class are searched a second time, and in two cells a distilled front is searched as
well, so that the candidate sets of Phase 12 can be compared. The verdict that is evaluated is that of the plain
front with the templates. Four other estimates are computed on each sample: the cross-validated sieve, the
penalized sieve of Phase 14, kernel IV and a control-function spline regression. Its specification is the docstring
of `experiments/phase17.py`, committed with `experiments/phase17/laws.json`, `experiments/phase17_size.py` and
`experiments/phase17_sensitivity.py` before its first search (commit `eac0cc4`), and the records and the report
were committed in `1d284eb`. The two scripts committed with it run no search: the first measures the rejection rate
of the true form by the statistic of the report with each of its guards removed, on samples of its own, and the
second scores the saved fronts of 320 runs of Phase 17 again with one tuning constant changed. A fourth script,
`experiments/phase17_enigh.py`, is not pre-specified: it computes functionals of the food-at-home Engel curve of
ENIGH 2022 across the forms that the data do not reject, with three new searches.
Phase 18 evaluates a final procedure against its simpler competitors. The refit, the selection, the report and the
check are those of Phases 12 to 17, unchanged; what changes is the candidate set. Each sample is searched three times
with the squared-error search, and the final procedure (`p3` in the records) is the three fronts pooled with the
eleven templates, with the amended verdict of Phase 15 on that set. Next to it the same code scores the method of
Phases 12 to 17 (`c1`, one front with the templates), the templates alone (`b`), the fronts of a moment-loss search
and of two searches that distil a sieve curve and a control-function curve (`m`, `e`, `f`, in two cells), all six
fronts pooled (`a`), the set with the true form inserted (`o`, laws inside the class) and two searches on rescaled
data (`u100`, `unorm`, in one cell). There are 32 laws (twenty outside the class and eight inside it, drawn once by a
seeded generator, and the four textbook laws), four cells (D1, D9 and D1 with a heteroskedastic error at n = 2,000,
D1 at n = 8,000) and four seeds: 512 samples and 2,560 searches. Six other estimates are computed on each sample:
the four of Phase 17 and two of `symiv.baselines.mliv`, a tuned kernel IV and an RKHS minimax estimator. Its
specification, with fifteen expectations (three primary), is the docstring of `experiments/phase18.py`, committed
with `experiments/phase18/laws.json` before its first search (commit `fe06032`); the records, the summary and the
scoring of the expectations were committed in `5b3415b`. Two of the three primary expectations failed, and four of
the twelve secondary ones cannot be decided from their wording (§8).
Phase 19 runs no search. It recomputes, on 216 runs of Phase 17 (the cells strong, het and D8, seeds 500 and 501,
the first search), the minimization behind the statistic of the report with a larger search over the constants
(`phase19_audit.py`), three versions of the statistic (`phase19_stat.py`: the conventional one, the guarded one that
the report uses and one with a calibrated critical value) and the set of all accepted constants of each form
(`phase19_fullset.py`). The second part of `phase19_stat.py`, a study of size and power on 4,800 samples of its own,
was specified before its draws; the rest of Phase 19 is not pre-specified. The scripts were committed before their
runs (commit `9d2f2e8`).
Phase 20 is the robustness of the applications and is not pre-specified: for the food-at-home Engel curve of ENIGH
2022, violations of the exclusion restriction, the survey weights, five repetitions of the search with their pooled
set, and the uncertainty of the functionals; for the Angrist–Krueger data and the simulated runs with several
regressors, a rank safeguard; for the orange-juice data, other covariance estimators; for every formula selected in
an application, a check of its domain. It runs six new searches on the ENIGH sample (one weighted, five unweighted).
Phase 21 is a re-analysis of the saved records of Phases 12 and 14 to 17 and is not pre-specified: it runs no search,
scores the templates alone on the 3,552 runs, and tabulates the verdict by law, the withheld verdicts and a fallback
rule; `phase21_chronology.py` lists what each evaluation fixed in advance.
Phase 22 recomputes the control-function deviation with `symiv.reduced_form_stable` on 9,911 saved selections of
Phases 15 to 17, 20 and 21 and of the exploration of Phase 15, and counts the verdicts that change; the scripts in
`experiments/phase22_checks/` examine the two numerical defects that led to it (§8). `phase18_expectations.py --part
stable` does the same for the 512 samples of Phase 18. The verdicts in the records of every phase are those of the
check as it was coded when the phase ran; the stable version is reported next to them and replaces none.
Phase 24 repeats the sixth evaluation on samples that share no draws. In every earlier evaluation
`symiv.dgp.simulate` seeded its generator with the seed alone, so for a given seed the laws and cells of a design
received the same draws of the instrument and of the shocks; Phase 24 calls the same function with a seed derived
for each sample from its labels (`symiv.derived_seeds`), and `--part check` verifies before the searches that no two
samples, fresh samples included, share an array. It keeps the thirty-two laws of Phase 18 and its three cells at
n = 2,000 (`strong`, `D9`, `het`), on twelve seed indices (700 to 711): 1,152 samples and 3,456 searches. The final
procedure `p3`, the sets `c1`, `b`, `s3only` and `o`, PySR's own pick `sr` and five baselines (the cross-validated
sieve, the penalized sieve, the tuned kernel IV, the RKHS minimax estimator and the control-function spline) are
computed by the code of Phase 18, unchanged; the cell at n = 8,000, the untuned kernel IV, the other candidate sets
and searches of Phase 18 and several of its secondary analyses are left out. It adds the elasticity d log f / d log x
at the quartiles of x (`symiv.elasticity`), with no expectation on it. Its specification, with six expectations
coded as a function of the records, is the docstring of `experiments/phase24.py`, committed with
`src/symiv/derived_seeds.py`, `src/symiv/elasticity.py`, their tests and the check of the draws
(`phase24/draws_check.md`) before its first search (commit `7276efb`); the records, the summary and the scoring of
the expectations were committed in `abeb44d`. Five of the six expectations were met; the one that was not is that
the penalized sieve would be closer to the law than `p3` in at least 60% of the runs outside the class (it is in
412 of 720, 57.2%).
Phase 25 is development work for the evaluations with several regressors, run on trial seed indices (1,990,000 and
above) that no evaluation uses, and not specified in advance: `phase25_trial.py` timed the components and tried the
procedure at one to three regressors and small samples (33 trial samples, `phase25/trial/summary.md`);
`phase25_pensieve.py` compared penalized sieves with the cross-validated sieves (216 trial samples, `pensieve.md`);
`phase25_generation.py` asked which generator of candidates (searches on y, searches on a nonparametric first step,
the compositional library, and pools of these) contains the true form (63 trial samples, `generation.md`; its run
stopped on its time budget with 27 units not run, §8); and `phase25_selection.py` compared selection rules on the
pooled candidates (34 trial samples, `selection.md`). Its code for several regressors went into `src/symiv` (the
modules of §4.1 whose names end in `multi`, with `library_compose.py` and `library_screen.py`), and its findings
motivated the procedure of Phase 26 (the paragraph "Why." of the docstring of `phase26.py`); the draw of the laws of
Phase 26 reads `phase25/trial/random_laws.json` to avoid the forms of the random laws used in the trials. The record
quotes none of its numbers. Its records are in `phase25/trial/`, committed with the specification of Phase 26
(`57a384a`) and, for the generation study, in `7074dd8`; they are not results, and no step of §5.4 repeats them.
Phase 26 measures a procedure for several regressors as curves over the number of regressors d = 1, 2, 3 and the
sample size n = 250, 500, 1,000, 2,000, 4,000 (homoskedastic), with a heteroskedastic cell at n = 1,000 for each d in
which the condition of its first step fails. Its procedure P (the record, `sec:lib-procedure`) is new: the
control-function spline as a first step (`symiv.baselines.multi`); the 40 forms of the compositional library
(`symiv.library_compose`: 73, 245 and 1,715 forms at d = 1, 2, 3, pre-screened in two stages at d = 3 by
`symiv.library_screen`) best fitted to the first step; three squared-error PySR searches on the first step's fitted
values (40 iterations, maximum size 15); the templates (`symiv.templates_multi`); every candidate refitted once by
GMM with the pilot weight, the formula minimizing J + BIC + 0.5 nodes ln(9 + d) selected, and the identification
report computed (for d = 1 the verdict is the amended verdict with the stable check; for d > 1 the report's, with
the check for several regressors recorded only). The arms T, LT, ST and O (the procedure of the earlier evaluations,
at n = 1,000 only), the true form with estimated constants (the oracle, for laws inside the class) and the baselines
of `symiv.baselines.multi` (the additive and tensor sieves, the penalized sieve, kernel IV, RKHS minimax, the control
function, the Cobb–Douglas and translog 2SLS, and at d = 1 the penalized sieve of the record) are computed on the same
samples. There are nine laws per d in three groups (listed; inside the class and on no list; outside the class),
written in the script or drawn once by `--part laws` and committed in `phase26/laws.json`, and 12 seed indices:
1,944 samples, each with a fresh sample and each drawn from its own hashed seed, and 7,776 searches. Its
specification, with eight expectations coded as functions of the records, is the docstring of
`experiments/phase26.py`, committed with the laws, the modules for several regressors and their tests before its
first sample (commit `57a384a`); `--part check` verifies the draws at the start of every run of its job and writes
`phase26/draws_check.md`. The records, the saved fronts, the summary and the scoring of the
expectations are in commit `f2f109d`: two of the eight expectations were met (E3 and E7) and six were not (E1, E2,
E4, E5, E6 and E8; `phase26/expectations.md`). The four figures of `--part figures` are PDF files, which the
repository holds only under `paper/figures/`, where copies of them are.
Phase 27 adds a curve over the strength of the instruments at d = 2 and n = 1,000: the first-stage coefficient takes
the values 0.15, 0.25, 0.4 and 0.6 (first-stage R² of each regressor on its own instrument 0.022, 0.059, 0.138 and
0.265, against 0.5 in Phase 26), on the nine laws of d = 2 in `phase26/laws.json`, with 12 seed indices: 432 samples
and 1,296 searches, each sample drawn from its own hashed seed. It runs the procedure, the arms (without O) and the
baselines of Phase 26 by that script's own code; `phase27.py` replaces at start-up only the functions that say which
samples exist and how they are drawn (§8). The cell of Phase 26 at d = 2 and n = 1,000 is shown as a fifth point,
which no expectation uses. Its specification, with six expectations coded as functions of the records, is the
docstring of `experiments/phase27.py`, committed with the check of its draws (`phase27/draws_check.md`) before any
search or estimate on its samples (commit `4940279`). The records, the saved fronts, the summary and
the scoring of the expectations are in commit `114835f`: one of the six expectations was met (W5) and five were not
(W1, W2, W3, W4 and W6; `phase27/expectations.md`). Copies of its four figures are in `paper/figures/`.
Phase 28 applies the procedure P of Phase 26 to data with two regressors, one of them exogenous: the budget shares of
eight categories of spending in the 32,007 households of the ENIGH 2022 sample of the earlier application (README
§12.9), as functions of per-capita quarterly monetary expenditure (in tens of thousands of pesos; endogenous) and of
household size (exogenous, its own instrument), with the logs of per-capita wages and of household size as
instruments (K = 36), every test clustered by the 9,003 primary sampling units and no survey weights. Its first step
keeps the residual spline of the endogenous regressor only (`symiv.baselines.multi_exog`, written for it, with four
tests); the rest of P, the arms T, LT and ST and the baselines are those of Phase 26 at d = 2, run by that script's
code. For each share it computes P's selection and report on all households; the expenditure elasticity and the
effect of household size at the median household and averaged over the interior, with their range over the forms
that the report does not reject and a count of the distinct functions among them; and a hold-out in which every
estimator fitted on a random half of the sampling units is tested on the other half: 24 run units (the eight shares
on all households and on each half), 72 searches and 16 analysis units. Its specification is the docstring of
`experiments/phase28_enigh2.py`, committed with `src/symiv/baselines/multi_exog.py`, its tests and two smoke tests on
3,000 households (`phase28/smoke/`, `phase28/smoke2/`, not evidence) before the run on the whole sample (commit
`5421435`); the records and the summary were committed in `a61ab72`, with `experiments/phase28_tables.py`, which writes
the tables of the record from them. A figure that was not fixed in advance (`experiments/phase28_figure.py`, commit
`8087699`) draws the two quantities for food at home over per-capita expenditure for every distinct function among
the forms not rejected. P's selection passes its S test for food at home (discordant: the floor of a `max` term is not
determined) and for food away from home (concordant), and fails it for the other six shares, four of which have no
candidate that the report does not reject.
Phase 29 is not an evaluation and was not specified in advance; it runs no search and draws no new sample. The run
records of Phases 26 and 27 hold every refitted candidate of P but the error of the selected one only.
`phase29_candidates.py --part records` draws each of their 2,376 samples again from its seed and writes one line
per sample with every candidate of P, its function, derivative and elasticity errors against the law, and its
distance from the control-function first step and from the sieve; four checks recorded with each line (the seed
text, the selection recomputed from the recorded scores, its error and the error of the first step against the
analysis record) hold in all 2,376, and `--part verify` refits the candidates of 12 samples from their saved fronts
and finds those of the run records. `phase29_rules.py` then explores, on those records, selection rules that add a
penalty on the distance from the first step and a verdict that bounds it; it prints its tables and writes no file.
Its samples are those of the two evaluations, read after their results, so nothing it prints is evidence. The plain
record file `phase29/candidates.jsonl` (104 MB) is above the size limit of the host and is ignored by git; its gzip
copy `candidates.jsonl.gz` is committed (commit `219623e`, with `verify.jsonl`, `reports.jsonl` and
`phase29_rules.py`; the script of the records in `693db45`; a correction of the counts of ties in `0bfb8a3`).
Phase 30 tests the rule that the exploration led to (above; `src/symiv/selection2.py`) on samples that no earlier
phase drew: the 27 laws, the data-generating process, the procedure P, the arms T, LT and ST, the oracle and the
baselines of Phase 26, run by that script's code, on seed indices 12 to 19 (Phases 26 and 27 used 0 to 11) under a
new seed tag; main cells d = 1, 2, 3 by n = 500, 1,000, 2,000, homoskedastic (648 samples), and weak cells at d = 2
and n = 1,000 with the first-stage coefficient 0.4 and 0.6 (144 samples): 792 samples and 2,376 searches.
`phase30.py` imports `phase26.py`, `phase27.py` and `phase29_candidates.py` and edits none of them; as `phase27.py`
does, it replaces at start-up only the functions that say which samples exist and how they are drawn, and after
the run and the analysis of a sample it computes the candidate record of Phase 29 for it. The arm O is not run, and
there is no heteroskedastic cell. Its specification, with seven expectations (C1 to C7) coded as functions of the
candidate records, is the docstring of `experiments/phase30.py`, committed with `src/symiv/selection2.py`, the
tables of the rule on the samples it was chosen on (`phase30/exploratory.md`, not evidence), a trial of 11 samples
on seed index 1,990,530 (`phase30/trial/`, not read by the analysis) and the job files before any sample of the
design was drawn (commit `299b481`); `--part check`, the first step of its job, draws the samples and verifies that
none shares an array with another or with a sample of Phases 26 and 27 (`phase30/draws_check.md`). The records, the
saved fronts, the summary and the scoring of the expectations are in commit `448c1dc`: all seven expectations were
met (`phase30/expectations.md`). What the test does not cover is stated in README §12.27 and in the record's
Section 7.6: the verdict is positive in a minority of samples (54 of 144 on listed laws with two or three
regressors), the reported estimate is level with the control-function spline over all samples (median error 0.105
against 0.101), no cell has the control-function condition fail or a first-stage coefficient below 0.4, and no
application was specified with the rule.
Phase 31 tests the same rule, with `src/symiv/selection2.py` and its constants unchanged, where the
control-function condition of the first step fails: the heteroskedastic cell of Phase 26 (`het = 0.5`) at
n = 1,000 with d = 1, 2, 3, the 27 laws, the procedure P, the arms T, LT and ST, the oracle and the baselines of
Phase 26, on seed indices 20 to 27 (Phase 30 used 12 to 19) under a new seed tag: 216 samples and 648 searches.
`phase31.py` imports `phase30.py`, and through it `phase26.py`, `phase27.py` and `phase29_candidates.py`, and edits
none of them; it replaces at start-up the functions that say which samples exist and how they are drawn, and the
loop over the samples, the three stages of a sample and the tables are those of `phase30.py`. The arm O is not run.
Its specification, with five expectations (H1 to H5) coded as functions of the candidate records, one of them (H3)
an expected failure of the rule, is the docstring of `experiments/phase31.py`, committed with the tables of the rule
on the 324 heteroskedastic samples of Phase 26 (`phase31/exploratory.md`: used samples, not evidence), a trial of 6
samples on seed index 1,990,531 (`phase31/trial/`, not read by the analysis) and the job files before any sample of
the design was drawn (commit `7da503e`); `--part check`, the first step of its job, draws the samples and verifies
that none shares an array with another or with a sample of Phases 26, 27 and 30, and that the errors are
heteroskedastic as the cell says (`phase31/draws_check.md`). The records, the saved fronts, the summary and the
scoring of the expectations are in commit `1b6c955`: four of the five expectations were met
(`phase31/expectations.md`). H1: all 11 positive verdicts are within 0.2 of the law. H2: outside the class the
verdict is positive in 0 of 72 samples. H4: on listed laws it is positive in 11 of 72. H5: on listed laws the
original selection is closer than the control-function spline in 62 of 72. H3, that the distance selection would be
farther from the law than the original one in more samples of groups A and B than it is closer, was not met
(closer in 33, farther in 32 of 144), which is no evidence of a gain and no evidence that the two selections are
level: the count did not repeat. On the 144 samples of groups A and B that Phase 34 drew in the same cell the
distance selection is closer in 23 and farther in 42 (`phase34/summary.md`, the tables of Phase 31 for `het50`; not
an expectation of that phase), as on the used samples of Phase 26 (34 and 63), so the three sets together say that
the distance term harms the selection in that cell. Those used samples had been read before Phase 31 was
specified; the rule was not chosen on them. The rule reports the spline in 61 of the 72
samples of listed laws (README §12.28; the record's Section 7.3).
Phase 32 is post hoc: nothing in it was specified before the data were analysed, and it is a description, not a
test of the rule and not a pre-specified result of the application. `phase32_enigh2_distance.py` applies the rule
of `src/symiv/selection2.py`, unchanged, to the candidates that Phase 28 saved for its 24 runs (eight budget shares
on all households and on each half of the hold-out; `phase28/runs.jsonl`), with no new search and no candidate set
refitted: `--part records` refits the first step from the work seed of each run, computes the distance of every
candidate from it as Phase 29 does, and records the two selections, the verdict, the functionals at the median
household and the hold-out statistics, with checks against the records of Phase 28 that hold in all 24 runs;
`--part report` writes `phase32/summary.md` from those records only. It edits no file of the earlier phases. On all
households the verdict of the rule is positive for one share of eight, food at home, with the formula that P
selected; it is positive in none of the 16 half-sample runs; for food away from home, the one share for which the
report of P was positive, it is withheld (distance 0.159; none of 81 candidates within 0.1); and on the hold-out
halves the spline, which the rule reports where its verdict is not positive, is rejected in 11 of 16 runs, the
formula of P in 12 and the formula of the distance selection in 11. The script, the records and the summary are in
commit `80fd69d` (README §12.29; the record's Section 7.5).
Phase 33 is an exploration on used samples, not specified in advance, and nothing it prints is evidence.
`phase33_explore.py` regenerates from their seeds, with no search, the 3,384 samples that have a candidate record in
Phases 29, 30 and 31 (the design samples of Phases 26, 27, 30 and 31), refits the first step and the sieve, checks
that each reproduces its record, and computes diagnostics that do not use the law and three further nonparametric
estimates (`--part diag`, `--part lm2`); `--part rules` scores 21 rules for the estimate to report where the
distance verdict is not positive, with the constants of each chosen on the samples of even seed index and the
tables on the odd ones, against three requirements whose thresholds were set after a first look at the tables; and
`--part nonpar` draws 756 further exploratory samples (first step only, tag `phase33-explore`) under other forms of
the error. Of the rules that choose among the formula of P, the distance selection, the spline and the sieve, one
meets the three requirements on the held-out half (`flag+J`: the formula of P where a test of the control-function
condition rejects and its J test passes at 50%), at one setting of the 36 of its grid and not on the half that
chose its constants; no other does. The rules that meet them on both halves use a different first step, the
extended control function, where an LM test of the control-function condition rejects; the level of that test and
the squared products were then fixed by hand, not by the split. It edits no file of the earlier phases. The script and
its records are in commit `e825d0b` (README §12.30; the record's Section 7.4, the paragraph on how the rule was
chosen).
Phase 34 tests that rule (R3 of `src/symiv/extcf.py`, above; the level of the test 0.0001; the constants of
`src/symiv/selection2.py` unchanged) on samples that no earlier phase drew, on seed indices 28 to 35 under new seed
tags. Part N has the first step alone, with no formula and no search: five forms of the error (homoskedastic;
heteroskedastic with `het = 0.25` and `het = 0.5`; a variance that is even in the instruments; confounding whose
sign changes with the instruments) by n = 500, 1,000, 2,000, d = 1, 2, 3, the 27 laws and eight seed indices, 3,240
samples. Part F has the procedure P with its searches, which remain on the unextended first step, by the loop of
Phase 30: n = 1,000, d = 1, 2, 3, the 27 laws and eight seed indices in three cells (`het = 0.5`, `het = 0.25`,
homoskedastic), 648 samples and 1,944 searches. `phase34.py` imports `phase31.py`, and through it `phase30.py`,
`phase26.py`, `phase27.py` and `phase29_candidates.py`, and `phase33_explore.py`, and edits none of them. Its
specification, with thirteen expectations (N1 to N6, F1 to F7) coded as functions of the records, one of them (F6)
a stated shortfall of the rule and one (F5) about Q4, is the docstring of `experiments/phase34.py`, committed with
`src/symiv/extcf.py`, the expectation functions scored on used samples and on 810 exploratory draws
(`phase34/exploratory.md`, `exploratory_N.jsonl`: not evidence), a trial of 15 first-step and 6 full samples on seed
index 1,990,534 (`phase34/trial/`, not read by the analysis) and the job files before any sample of the design was
drawn (commit `f22e4c1`); `--part check`, the first step of its job, draws the samples and verifies that none shares
an array with another, with a design sample of Phases 26, 27, 30 and 31 or with an exploratory draw of Phases 33
and 34, and that the error of each form is what the form says (`phase34/draws_check.md`). The records, the saved
fronts, the summary and the scoring of the expectations are in commit `4cc3444`: all thirteen expectations were met
(`phase34/expectations.md`), F6 among them, for which "met" means that the shortfall occurred: on listed laws at
`het = 0.5` R3 is farther from the law than the formula P selects in 42 samples and closer in 23 of 72. The
thirteen are not thirteen independent successes: N4 follows from N1, N5 and F7 ask only that the estimate be no
worse than the spline, F5 is about the variant Q4, and F6 is the shortfall; and their thresholds were set with
exploratory draws of the same forms and sizes, and the used full samples, in view. The specification states, and
README §12.31 and the record's Section 7.4 repeat, that the extended regression has the form by which the
heteroskedastic cell breaks the control-function condition and was built for that cell after its results had been
read; that the forms `even` and `sign` are of the same kind, a function of the shocks times a function of the
instruments, were written by the author of the rule and were tried on exploratory draws before the expectations
were set (the squared products are in the rule because the even form needs them); that the level 0.0001 is a
threshold of the rule and not a size (LM2 rejects in 3% of the homoskedastic samples of Part N, and in 6 of 72 at
n = 2,000 with d = 3); that `het = 0.1` is not in the design; and that inference after the pre-test is not
addressed.
Phase 35 is post hoc: nothing in it was specified before the data were analysed, it was written after the results
of Phases 28 and 32 had been read, and it is a description, not a test of the rule and not a pre-specified result
of the application. `phase35_enigh2_extcf.py` applies the extended first step of Phase 34 to the 24 runs of Phase
28, with no search and no candidate refitted, and edits no file of the earlier phases. The rule as tested is not
defined there: household size is exogenous and its own instrument, its first-stage residual is rounding noise
(a standard deviation of about 1e-14 in every run), `symiv.extcf.fit_extended` does not reproduce the first step of
the application in any of the 24 runs and would form 4 of its 8 products with that residual (`--part check`,
`phase35/check.jsonl`, which records structure and no value of the test). The script therefore applies an adapted
form, `fit_extended_exog`, with the residual of the endogenous regressor only (4 products, 4 degrees of freedom;
the level 0.0001, the statistic, x2 and R3 unchanged), and `--part records` refuses to run without `--adapted`.
Three things were committed before the application was run (commit `b7fcccd`): the adapted form; a calibration of
its test on the application's own regressors, instruments and sampling units, with outcomes generated from the
first-step fit of each run so that the control-function condition holds (`--part null`: 1,200 draws, 25 per share,
scheme and sample; `phase35/null.jsonl`, `null.md`); and the rule for reading the result, written before the
calibration was run (above 10% of rejections at 0.0001 under scheme A on the whole sample, a rejection on the data
would not be read as a failure of the condition). Under scheme A, a wild bootstrap by sampling unit, the adapted
test rejects at 0.0001 in 0 of 200 draws on the whole sample and in 1 of 200 on the first half, so the application
is read with R3 as the rule defines it; at a nominal 5% it rejects in 9.0% of the draws on the whole sample
(standard error 2.0; the Wald test clustered by sampling unit, which is not the rule, in 4.5%), and x2 is farther
from the truth than the spline in 153 of the 200. The calibration does not cover a share function outside the span
of the first step's basis. A toy design in which the condition holds exactly (`--part toy`, `phase35/toy.jsonl`:
the sample of `tests/test_multi_exog.py` at four standard deviations of the structural noise, n = 1,000 and 3,000,
40 seeds) shows that the test can reject where the condition holds: at n = 3,000 the adapted test rejects in 40,
28, 12 and 0 of 40 samples at noise 0.03, 0.06, 0.1 and 0.3, and `fit_extended` given the same first step in 40,
33, 9 and 0; with the true shock in the place of the first-stage residual the adapted test rejects in none of the
320 samples. The statistic is that of the rule of Phase 34, so the property concerns that rule too; no design in
which every regressor is endogenous was run at small noise. The application (`--part records --adapted`,
`phase35/records.jsonl`; `--part report`, `phase35/summary.md`; commit `60f9909`): on all households LM2 rejects
for three shares of eight (energy, public transport, communications), for which R3 is x2; on the halves it rejects
in 3 of 16 runs, and on all three samples for communications only; for food at home it does not reject (p =
0.0003) and R3 is the formula. On the hold-out halves x2 is rejected in 12 of 16 runs and the spline in 11 (README
§12.32; the record's Section 7.5, with the toy design in Section 7.4 and the limit in Section 7.6).

Phase 36 is exploratory: nothing in it was specified in advance, it runs no search and refits no recorded candidate,
and every sample of the evaluations that it uses had been read before, so nothing in it is evidence for a rule or an
interval. It has five parts. (1) The arms of Phase 26 on listed laws (`phase36_arms_table.py`, the record's Table 2;
commit `aea18f0`). (2) Rules that try the listed forms first (`phase36_listfirst.py`, `phase36/listfirst/`): on the
4,032 candidate records of Phases 26, 27, 30, 31 and 34, why the searches displace the true form on listed laws, 34
families of rules with constants chosen on the samples of even seed index and scored on the odd ones, the J test of the
records and the base rates of the distance verdict; and the distance rule, unchanged, on the saved candidates of the
one-regressor evaluations of Phases 17, 18 and 24. (3) The strength of the instruments of the same samples and of the
application of Phase 28 in conventional units (`phase36_strength.py`, `phase36/strength/`; the record supplement's Table S101
by `phase36_strength_table.py`), which is descriptive. Parts 2 and 3 are in commit `cce9fd4`. (4) Intervals for an
elasticity with the form selected on one half of a sample and estimated on the other (`phase36_inference.py`,
`phase36/inference/`; commit `ec53be8`), on 168 samples of Phases 26 and 27 (README §12.33; the record's Sections 6.1,
6.4, 7.1, 7.2 and 7.6).
(5) One procedure built on the control function, `symiv.formula_cf.fit_formula` (README §12.33): a formula estimated
by least squares beside the spline of the first-stage residuals (`phase36_pcf.py`, `phase36/pcf/`), two tests of it
(`phase36_pcf_lf.py`, `phase36_pcf_lfg.py`), its rehearsal on 864 samples (`phase36_formula.py`, `phase36/formula/`),
intervals that repeat the selection (`phase36_pcf_boot.py`, `phase36/inference/boot_pcf.*`) and, post hoc, the Engel
curves of Phase 28 (`phase36_enigh_formula.py`, `phase36_enigh_boot.py`, `phase36_enigh_size.py`, `phase36/enigh/`), to which three more post hoc programs were added later: the distances of the formulas from the spline with the constants of food away from home (`phase36_enigh_distance.py`; commit `f63e47d`), the check of the control-function condition with a test of the moments alone (`phase36_enigh_check.py`, `symiv.cfcheck`; commits `6dc3c1a` and `847544e`), and the first step fitted with the survey weights (`phase36_enigh_weights.py`; the program in commit `fb0b0af`, its records in `8cab6a7`).
These programs fit the recorded candidates again by another criterion; they change no record of an earlier phase.

Phase 37 is the first of the two evaluations of the paper (README §12.34). Its specification, the docstring of `experiments/phase37.py`,
was committed and pushed before any sample of the design was drawn (commit `d68748e`, 05:19:04 on 20 December 2026;
the thresholds are those of commit `874937d`). The laws were drawn before it by `experiments/phase37_laws.py`, which
was committed before it ran (commit `47bad8c`; the laws in commits `5c8d3c3`, `fd5e0b0` and `97b3cae`), and a pilot of
the two new designs on laws of Phase 26 (`phase37_designs.py`, `phase37/pilot/`, exploratory) was read before the last
threshold was written. The design: 54 laws (six per group and number of regressors), six cells (n = 500, 1,000 and
2,000 with π = 1; n = 1,000 with π = 0.4; the designs `skew` and `hfs` at n = 1,000) and three seed indices, 972
samples. The check of the draws is in commit `797ea31`; the records, the search fronts and the reports in `f5fb7b6`,
with `phase37_tables_971.py`; the figures in `f6fed62`; the post hoc analysis in `ffec2fa` and `78b71a4`, its sections 5 to 7 in `f63e47d` and `076628e`, and the results by the signal-to-noise ratio of the law (`phase37_snr.py`, `phase37/snr.md`; post hoc) in `ebdac7c`. All ten expectations are
met on 971 samples; the 972nd fails in every pass (§5.4, step 31). After the evaluation, and not part of it: the check of the control-function condition and the test of the moments alone on one new sample of 32,000 observations per law with one or two regressors and per design (`phase37_checkn.py`, `phase37/cfdev/checkn.*`; development, post hoc; commit `6dc3c1a`), and development on the 971 samples, computed after the results had been read, which chose what a later evaluation tests: estimators that use the control function as the procedure does, intervals for the spline and the check on each sample (`phase37_cfdev.py`, `phase37_cfdev_report.py`, `phase37_splinej.py`; the records `phase37/cfdev/records.jsonl` and `splinej.jsonl` with `report.md` in commit `8cab6a7`), from which `phase37_cfdev_tables.py` writes `paper/tables/supp_cfdev_*.tex`, which the supplement no longer prints; intervals for the spline with less smoothing on the same samples (`phase37_splineci.py`; `phase37/cfdev/splineci.jsonl`, commit `4e84e44`), whose rows are in `supp_cfdev_intervals.tex`; and the sensitivity to three fixed choices of F (`phase37_sens.py`; `phase37/sens/`) and the procedure with the searches run again (`phase37_seeds.py`, commit `0bc259d`; `phase37/seeds/`), whose numbers are in `phase37/sens/report.md` and `phase37/seeds/report.md`; the supplement prints those of the second, set by hand (`tab:seeds`; §4.2).

Phase 38 is a second evaluation specified before any of its samples was drawn (README §11). Its specification, the docstring of `experiments/phase38.py`, is in commit `aa290ce` (20:05:32 on 21 December 2026). It tests F3, whose two levels and the interval of the spline that it scores were set from the development records of Phase 37 before that commit. The laws were drawn before the specification by `experiments/phase38_laws.py` (commits `2f69063`, `ebdac7c` and `5057f0a`; the laws in commit `8b5b005`). The design: 72 laws (for each number of regressors, six listed, six of the class on no list, six outside the class and six near the class), seven cells at n = 1,000 (`symiv.dgp.designs38`: `base`, `noisy` and `weak`, in which the control-function condition holds, and `hfs2`, `hfs5`, `zdep` and `inter`, in which it fails) and two seed indices, 792 samples, with fourteen expectations. The run ended on 23 December 2026 with all the records of 791 of the 792 samples: one sample fails in the same step at every attempt (§5.4, step 32; §8). Seven of the fourteen expectations are met (E2, E6, E7, E8, E12, E13 and E14) and seven are not (E1, E3, E4, E5, E9, E10 and E11): `experiments/phase38/expectations.md`, README §12.35. The check of the draws, the records, the search fronts, the reports and the logs of the job are in commit `992a363`; the tables of the paper on this evaluation, written from the records by `experiments/phase38_tables.py` after the results had been read, are in commit `ebac7b7`.

Phase 39 is an application specified before any model was fitted on its data (README §11): F3 on three public samples of household budgets, 36 units, with seven expectations. Its specification, the docstring of `experiments/phase39.py`, is in commit `a9d7ea9`. Its data are not in the repository and are downloaded by hand (§2). Its 36 units ran in one pass without an error, and six of its seven expectations were met (README §12.36; §5.4, step 33). The records, the fronts of its searches and the logs of its job are in commit `29db2cf`; the supplement of the paper reports it in its section on the first-ranked formula on the three samples (`sec:supp-engel-first`); the paper reports the application with the procedure that it proposes, from the records of Phase 41.

Phase 40 has two parts, both after the results of Phases 37 to 39 had been read (README §12.37, §12.38). The development comparison (`phase40_dev.py`; post hoc) draws the samples of Phases 37 and 38 again with their saved fronts and computes every variant of what could be reported; it chose the procedure of the paper, the average of the tested forms with the interval that repeats the tests, and the table `tab:region-main` of the paper reports that procedure on those samples (`phase40_region_tables.py`). The study of the two tests and the check at fixed forms (`phase40_size.py`) was specified in commit `ab7031f` before it was run: 238 cells, 160,400 replications, none failed.

Phase 41 is the study that tests the procedure of the paper on a design fixed in advance (README §12.39): a Monte Carlo calibrated to the three household samples of Phase 39, 24 cells and 9,600 replications, and the application again, 15 units, with 14 and 4 expectations. Its specification, the docstring of `experiments/phase41.py`, is in commit `d66de54`, and the program that scores the expectations in commit `a4e95a6`. No replication failed; nine of the 14 expectations were met in full and one in two of its three parts, and three of the 4 of the application. The records are in commit `0a47978`; the records of the Monte Carlo are committed compressed (`phase41/mc.jsonl.gz`; §5.4, step 35, says how to restore the plain file that the programs read). The paper reports it in its Sections 6 and 7.2 and in Sections S2 and S3 of its supplement, with tables written by `phase41_tables.py` and a diagnostic of shape by `phase41_shape.py`, both written after the results had been read.

Phase 42 is the study that tests the same procedure, unchanged, with two regressors (README §12.40): a Monte Carlo calibrated to the household survey of Phase 28 (the share of food at home on expenditure per head, endogenous, and household size, exogenous), 19 cells and 3,660 replications against rivals with interactions, 300 units on the constants of the procedure and 60 with 399 resamples, and the applications, the eight budget shares of the survey and the three samples of Phase 39 with 999 resamples, with 18 and 5 expectations. Its specification, the docstring of `experiments/phase42.py`, is in commit `3c68a7f`. No replication failed; nine of the 18 expectations were met, and four of the 5 of the applications (A1 to A4; not A5). The application stopped on the seven shares other than food at home with an error of the code of the specification (a `KeyError`: `app_task` reads the calibrated truths of a share, which the calibration file holds for food at home only, to get the points of evaluation). `experiments/phase42_shares.py`, committed (`509d9e8`) before any result of the phase was read, runs the same `app_task` for those seven with the points computed by the same lines and nothing of the calibration; `phase42.py` is unchanged, and the error records of the first attempts are kept in `phase42/app.jsonl`. The records are in commit `82f45e5`. The paper reports the study in its Sections 5 and 7 and in Section S1 of its supplement, with tables written by `phase42_tables.py`, which was written after the results had been read and adds no estimate. Phase 43 (`experiments/phase43_scope.py`) is a scoping of plant-level production data, not pursued; nothing of it is in the paper.

Phase 44 is the benchmark of the paper (README §12.41; Section 5 of the paper): the same procedure, unchanged, with its three searches among the candidates in every replication, against a polynomial in logs with its degree by BIC, by AIC and by cross-validation, averages over degrees, a post-lasso, a choice among the templates and the rules without the tests, in the design of Phase 42 with fifteen truths at 2,000 households and five at 8,000, and five further blocks (samples drawn from the survey itself, the control spline, 399 resamples, the size of the tests up to 32,000 households, the applications again): 52 cells and 17,411 units, with 13 expectations. Its specification, the docstring of `experiments/phase44.py`, is in commit `48f9c12`. No unit failed; ten of the 13 expectations were met, and H11, H12 and H13 were not. The records are in commit `3626dc1`; those of the Monte Carlo are committed compressed (`phase44/mc.jsonl.gz`; §5.4, step 37, restores the plain file), and the tables, the figures and `phase44/facts.md` are in commit `fb2ab06`. The program has one defect, which did not occur in the committed run: started again during or after its last block, it computes the 11 units of the applications a second time (§5.4, step 37; §8).

Phase 45 is an application specified before its data were read (README §11, Phase 45): the bias of the consumer price index read from the drift of the food Engel curve over five waves of the Mexican survey, 2016 to 2024, by the linear form of the literature and by the procedure, with a decision rule and three expectations. Its specification, the docstring of `experiments/phase45.py`, is in commit `e44d92c`, made when only the wave of 2022 had been read; `experiments/fetch_waves.py` downloads the four other waves and the price indices from public files (§2). Nine units, none failed; the records are in commit `502deb8`.

The procedure of the paper has a function of its own, `symiv.tested_average.fit_tested_average` (README §13, usage). The experiments do not call it: they compute the same estimator and interval in `experiments/phase41.py`, and `tests/test_tested_average.py` checks that the two agree on one replication of two cells of the design of Phase 41, one of them with clusters (it needs the samples of `data/candidates/` and is skipped without them; about a minute). With exogenous regressors the function is `symiv.tested_average_x.fit_tested_average_x`, in a module of its own that leaves the others unchanged (at most three regressors in all, every one positive, at least one endogenous). `tests/test_tested_average_x.py` checks on simulated samples, with independent rows and with clusters, that it agrees with `estimators` of `experiments/phase42.py` and, with no exogenous regressor, with `symiv.tested_average`; it needs no data file and takes about two minutes, and its one test marked `julia` three more. `examples/tested_average_exogenous.py` is a usage example (under a minute).

The replication is the full rerun; a shorter recomputation checks it:

- **The full rerun** (§5.4; about 62 hours of compute for Phases 2 to 10 and, as measured on a shared machine, up to about 95 more for Phase 11, about 28 more for Phase 12, about 11 more for Phase 13, about 7 more for Phase 14, about 3.6 more for Phase 15, about 4.3 more for Phase 16, about 34 more for Phase 17, about 29 more of wall time with three workers for Phase 18 (87 summed over its runs), about 32 worker-hours more for Phase 19, about 12 more for Phase 20, about 11 more, summed over its runs, for Phase 21, under one more for Phase 22, about 37 more of wall time with two workers for Phase 24 (74 summed over its records), about 1.2 more for the draw of the laws of Phase 26 and about 75 more of wall time for its run and analysis (74.4 for the run, the first 22.2 with three workers and the other 52.2 with four, and 41 minutes for the analysis with four; 274.9 worker-hours summed over its run records and 2.7 over its analysis records), about 11.3 more with four workers for Phase 27 (11.2 for its run and 8 minutes for its analysis; 44.6 and 0.5 worker-hours summed over its records), about 14.5 more of wall time with one worker for Phase 28 (14.4 for its 24 run units and 9 minutes for its analysis), about 1.7 more with three workers for the candidate records of Phase 29, which run no search, about 21.8 more of wall time with three workers for Phase 30 (its run, which includes the analysis and the candidate record of each sample; 62.7 worker-hours summed over its run records, 1.2 over its analysis records and 1.4 over its candidate records), and about 8.7 more of wall time with three workers for Phase 31 (its run, as that of Phase 30; 25.4 worker-hours summed over its run records, 0.3 over its analysis records and 0.4 over its candidate records), 95 seconds for Phase 32, which runs no search, about 1.0 more with two workers for the exploration of Phase 33, which runs no search (about 50 minutes for its diagnostics and about 12 for the second pass; its two other steps were not timed), and about 25.2 more of wall time with three workers for Phase 34 (8 minutes for its 3,240 first-step samples, which run no search, and 25.0 for the run of its 648 full samples, as that of Phase 30; 72.5 worker-hours summed over its run records, 1.0 over its analysis records and 1.3 over its candidate records), and about 25 minutes with two workers for the calibration of Phase 35, which runs no search (3,010 worker-seconds summed over its 1,200 draws; no log was kept), with 52 seconds for its 24 records; its check and its toy design were not timed), and, for Phase 36, which runs no search, 7,450 seconds with two workers for the run of its intervals and 1,402 with one process for its one-regressor recomputation, its other timed steps taking less than five minutes each, and for its procedure built on the control function about 5.8 worker-hours with two workers for the estimation of the recorded candidates and 4.2 for the bootstrap, its other timed steps taking less than an hour each in worker-time; and about 30.7 more of wall time with three workers for Phase 37 (80.9 worker-hours summed over its run records, 58.3 of them in its 2,913 searches, 1.8 over its analysis records, 2.2 over its candidate records and 6.9 over its formula records; the draw of its laws, 2.2 hours, and the pilot of its designs, about an hour, are not repeated by the chain; the check at n = 32,000 that the chain runs after it, with no search, takes about 4 minutes, the results by signal-to-noise about 10 seconds and the tables of the development, which the chain writes only where the development records are present, about 11; the development itself, 12.4 worker-hours with three workers, 534 seconds for the check on each sample and 3.0 worker-hours for the intervals with less smoothing, is not run by the chain); about 47.7 more of wall time with three workers on a laptop with four cores for Phase 38, about 12.3 of them with the laptop in hibernation or standby (126.5 worker-hours summed over its records, 91.5 of them in its 3,240 searches; its tables were not timed); and about 1.1 more with three workers for Phase 39 (3.2 worker-hours summed over its records, 2.0 of them in its 153 searches; its tables were not timed); about 11 more in one process and 18 worker-hours more for Phase 40, about 25.4 more for Phase 41, about 41.5 more for Phase 42 and about 6 for its applications, about 72 more for Phase 44 and about 3.2 more for Phase 45, each with three workers (§3.3). It runs every search and every analysis from an empty
  results directory. The searches themselves are stochastic (§3.4), so the rerun reproduces the recovery rates in
  distribution, within the intervals printed in each summary, and the data-only statistics exactly (§5.7).
- **The check: recompute from the saved searches** (§5.5; about 13 hours, about 8 more for the Phase 11 re-analyses, about 24 more for Phase 12, summed over its runs, about 8 more for Phase 13 and up to about 6 (the scoring was not timed apart from the searches) more for the scoring and the analysis of Phase 14, up to about 3.6 more for Phase 15, of which the scoring, not timed apart from the searches either, is all but two minutes, and up to about 4.3 more for Phase 16, of which the scoring of its 384 saved fronts, not timed apart from the searches either, is all but the 47 seconds of the analysis, and up to about 34 more for Phase 17, of which 15.0 are the run step, whose scoring of the 1,420 saved fronts was not timed apart from the searches either, 8.4 the analysis, 8.4 the size study, 1.5 the sensitivity study and half an hour the analysis of the ENIGH functionals; for Phase 18, the 33.6 hours of scoring summed over its 512 samples and the 3.3 of its analysis; for Phase 24, the 28.9 hours of scoring summed over its 1,152 samples and the 34 minutes of its analysis with two workers; for Phases 26 and 27, the 95.4 and 14.1 worker-hours of scoring summed over their 1,944 and 432 samples (the 274.9 and 44.6 worker-hours of their run records less the 179.4 and 30.6 of their 7,776 and 1,296 searches; not timed apart as wall time) and the 41 and 8 minutes of their analyses with four workers; for Phase 28, about 12.3 hours with one worker (the 14.4 hours of its run less the 2.1 of its 72 searches; the identification reports of its eight whole-sample units are 8.9 of them) and the 9 minutes of its analysis; for Phase 30, the 26.5 worker-hours of scoring, analysis and candidate records summed over its 792 samples (the 62.7 worker-hours of its run records less the 38.8 of its 2,376 searches, with the 1.2 and 1.4 of its analysis and candidate records; not timed apart as wall time); for Phase 31, the 9.1 worker-hours of scoring, analysis and candidate records summed over its 216 samples (the 25.4 worker-hours of its run records less the 17.1 of its 648 searches, with the 0.3 and 0.4 of its analysis and candidate records; not timed apart as wall time); for Phase 34, the 8 minutes of its first-step samples, which run no search, and the 25.7 worker-hours of scoring, analysis and candidate records summed over its 648 full samples (the 72.5 worker-hours of its run records less the 49.3 of its 1,944 searches, with the 1.0 of its analysis records and the 1.3 and 0.2 of its candidate records and of their extension; not timed apart as wall time); Phases 19, 21, 22, 29, 32, 33, 35 and 36 run no search, so the check repeats them in full (1.7 hours with three workers for Phase 29, 95 seconds for Phase 32, about 1.0 hours with two workers for the two timed steps of Phase 33, about 25 minutes with two workers and 52 seconds for the two timed steps of Phase 35, 7,450 seconds with two workers and 1,402 with one process for the two long steps of Phase 36, and about 5.8 and 4.2 worker-hours with two workers for the estimation of the candidates and the bootstrap of its procedure built on the control function); for Phase 37, whose fronts are saved in `phase37/search_cache/` (commit `f5fb7b6`), so that with them in place its run step repeats everything but the searches, the 33.5 worker-hours summed over its 971 samples (the 80.9 worker-hours of its run records less the 58.3 of its 2,913 searches, with the 1.8, 2.2 and 6.9 of its analysis, candidate and formula records; not timed apart as wall time), its check at n = 32,000, which runs no search, in full (about 4 minutes), the results by signal-to-noise and the tables of the development in full (about 10 and 11 seconds), and, if wanted, the development on its samples, which runs no search either (12.4 worker-hours with three workers, and 534 seconds); for Phase 38, whose fronts are saved in `phase38/search_cache/` (commit `992a363`), so that with them in place its run step repeats everything but the searches, about 35 worker-hours summed over its samples (the 126.5 of its records less the 91.5 of its 3,240 searches; not timed apart as wall time), and its tables in full (not timed); for Phase 39, whose fronts are saved in `phase39/search_cache/` (commit `29db2cf`), so that with them in place and its three data files in `data/candidates/` (§2) its run step repeats everything but the searches, about 1.3 worker-hours (the 3.2 of its records less the 2.0 of its 153 searches; that rerun was not made), and its tables in full (not timed); of Phase 20 the check repeats everything but its six searches, which took 15 minutes). Every symbolic-regression search from
  Phase 4 on saved its Pareto front. Everything downstream of the fronts (constant refits, selection, metrics, the
  identification diagnostic, the inference simulations, the reports and figures) is pure Python with fixed seeds, and
  recomputing it from the committed fronts should give the committed rows again (§3.4 says what was verified and
  what was not).

Contents: 1 Package · 2 Data · 3 Requirements (software, hardware, runtime, randomness) · 4 Code · 5 Instructions ·
6 Tables and figures · 7 Inventory · 8 Known issues · 9 Licence and contact.

---

## 1. What the package contains

| Path | Content |
|---|---|
| `src/symiv/` | The method: data-generating processes, instrument bases and the GMM criterion, the PySR wrappers and the Julia loss, GMM refits with the pilot robust weight or the candidate's own two-step weight, selection rules, recovery and error metrics, the identification diagnostic, the reduced-form check of the selected formula (`reduced_form.py`, with a numerically stable version in `reduced_form_stable.py` and a weighted one in `reduced_form_weighted.py`), the range of a functional over the accepted constants of a form (`envelope.py`), the domain check of a formula (`domain.py`), the rank safeguard (`rank_guard.py`), the template library, the baselines, the seeds derived from the labels of a sample (`derived_seeds.py`) and the elasticity by a central difference (`elasticity.py`); for several regressors (Phases 25 to 28), the simulator (`dgp/multi.py`), the instrument basis (`criteria/multi.py`), the compositional library and its pre-screen (`library_compose.py`, `library_screen.py`), the templates (`templates_multi.py`), the baselines (`baselines/multi.py`, and `baselines/multi_exog.py` for exogenous regressors), the reduced-form check (`reduced_form_multi.py`) and the errors (`metrics_multi.py`); the selection rule and the verdict that use the distance from the first step, tested in Phases 30 and 31 and applied after the fact in Phase 32 (`selection2.py`); the extended control function, the test of the control-function condition and the estimate reported behind it, tested in Phase 34 (`extcf.py`); the form of it adapted to an exogenous regressor, applied after the fact in Phase 35, is not in the package but in `experiments/phase35_enigh2_extcf.py`; the procedure built on the control function, from the last part of Phase 36 and evaluated in Phase 37: the parametric control function (`pcf.py`), its two tests (`lackfit.py`), the procedure in one call (`formula_cf.py`, `fit_formula`) and its bootstrap intervals (`formula_boot.py`), with the designs `skew` and `hfs` (`dgp/multi_designs.py`) and the adaptive sieve (`baselines/adaptive_npiv.py`); and, written after Phase 37 and applied post hoc, the check of the control-function condition (`cfcheck.py`: the J test of the instruments' moments at the control-function spline, and Hansen's J of the sieve on the moments alone); and the designs of Phase 38 (`dgp/designs38.py`: `base` with its parameters, `hfs` with its strength a parameter, `zdep` and `inter`). |
| `experiments/*.py` | One script per experiment stage (§4). Each writes one JSON line per run and a Markdown summary. |
| `experiments/phase2/` … `phase21/`, `phase22_checks/`, `phase24/`, `phase26/`, `phase27/`, `phase28/`, `phase29/`, `phase30/`, `phase31/`, `phase32/`, `phase33/`, `phase34/`, `phase35/`, `phase36/`, `phase37/`, `phase38/`, `phase39/` | The run records (`*.jsonl`, `*.json`), the summaries (`*.md`) and the figures (`*.png`) that README §12 quotes (§7 lists them with record counts); with the laws of Phase 26 (`phase26/laws.json`) and the saved search fronts of Phases 26, 27, 28, 30, 31, 34, 37 and 38 (`search_cache/`); the laws of Phase 37 (`phase37/laws.json`, merged from `laws_d1.json` to `laws_d3.json`) and the pilot of its designs (`phase37/pilot/`, exploratory); the candidate records of Phase 29 as a gzip file (`phase29/candidates.jsonl.gz`; the plain file is ignored by git); the exploratory and post hoc records of Phase 36 in the folders `phase36/listfirst/`, `phase36/strength/`, `phase36/inference/`, `phase36/pcf/`, `phase36/formula/` and `phase36/enigh/`; the check of the control-function condition at n = 32,000 after Phase 37 and the development on its samples in `phase37/cfdev/` (`checkn.jsonl`, `checkn.md`; `records.jsonl`, `splinej.jsonl`, `splineci.jsonl`, `report.md`), its sensitivity study (`phase37/sens/`: `records.jsonl`, `report.md`) and its searches run again (`phase37/seeds/`: `sim.jsonl`, `app.jsonl`, `report.md` and the fronts in `cache/`); the laws of Phase 38 (`phase38/laws.json`, merged from `laws_d1.json` to `laws_d3.json`), with the records of its run and the logs of its job (`phase38/logs/`); also the development records of Phase 25, the exploratory records of Phase 33 and the trial runs of Phases 26, 27, 30, 31, 34, 37, 38 and 39 in their `trial/` folders, which are not results. |
| `tests/` | 263 pytest tests: 253 pure-Python tests run by default (two of them, in `test_reduced_form.py`, are of the reduced-form check; `test_reduced_form_stable.py`, `test_reduced_form_weighted.py`, `test_envelope.py`, `test_domain.py`, `test_rank_guard.py` and `test_mliv.py` test the modules added for Phases 18 to 22, `test_derived_seeds.py` and `test_elasticity.py` (13 tests) those added for Phase 24, `test_library_compose.py`, `test_library_screen.py` and `test_multi.py` (44 tests) the modules for several regressors of Phases 25 to 27, `test_multi_exog.py` (4 tests) the first step of Phase 28, `test_procedure.py` (16 tests, 10 of them run by default) the procedure in one call, `symiv.fit_p`, against saved trial runs, and `test_extcf.py` (12 tests, added with Phase 35) the extended control function, its test and the reported estimate of `extcf.py`, one of them that the adapted function of Phase 35 returns what `fit_extended` returns when every regressor is endogenous, and `test_formula_cf.py`, `test_formula_exog_cluster.py`, `test_formula_boot.py`, `test_lackfit.py`, `test_adaptive_npiv.py` and `test_multi_designs.py` (37 tests: 5, 5, 5, 7, 6 and 9) the modules of the procedure built on the control function, its designs and the adaptive sieve, and `test_cfcheck.py` (3 tests) the test of the moments alone of `cfcheck.py`, `moments_j`; its check at the spline, `spline_j`, has no test of its own), 3 PySR integration tests (marker `julia`: two of `test_search.py` and one of `test_procedure.py`) and 7 tests with the marker `slow` (2 DeepIV training tests and 5 of `test_procedure.py`). |
| `README.md`, `THEORY.md` | The research plan with results (§12) and the theory with proofs and a referee log. |
| `replication/requirements-frozen.txt` | The exact Python environment of the reported runs (`pip freeze`). |
| `replication/julia/Project.toml`, `Manifest.toml` | The exact Julia environment that PySR installed (SymbolicRegression.jl 2.5.1 and its dependency tree). |
| `replication/checksums.sha256` | SHA-256 of every committed result file (337), with LF line endings as git stores them, to check that a copy is intact on any system; `replication/verify_checksums.py` checks and writes it (§7). It covers the files directly under a folder `experiments/phase*/` and, of those in subfolders or compressed, the records and reports of Phase 40 and `phase41/mc.jsonl.gz`, so it has none of the records of Phase 36 and not the search fronts, the pilot, the trial, the check at n = 32,000 or the development records of Phase 37 (`phase37/search_cache/`, `pilot/`, `trial/`, `cfdev/`); of Phase 38 it has the four files of the laws and the nine files of its run that are directly under `phase38/`, and not its search fronts, its logs or its trial. |
| `replication/table_map_numbers.py` | Brings the map of the tables of the paper and its supplement in §7 in line with a new build: reads the numbers of the labels from `paper/main.aux` and `paper/supplement.aux`, renumbers and sorts the rows, moves a row to the map of the document that has its label, renumbers the lists of sections, and lists the labels without a row and the rows without a label; `--write` rewrites this file. Numbers quoted in the prose here and in README.md are not touched |
| `replication/clear_results.py` | Removes or moves aside the committed results so a rerun starts from scratch (§5.4). It leaves `experiments/phase12/DECISION.md` in place: that file is the rule written before the results of Phase 12, and no script regenerates it. It does not see files in subfolders, so the records of Phase 36, the search fronts of Phases 37 and 38 (`phase37/search_cache/`, `phase38/search_cache/`) and the records of the check at n = 32,000 and of the development of Phase 37 (`phase37/cfdev/`) are moved aside by hand; it does list the laws of Phases 37 and 38 (`phase37/laws*.json`, `phase38/laws*.json`), which are data of those phases and are restored before they run (§5.4). |
| `replication/run_all.cmd`, `run_all.sh` | The chain of §5.4 for Phases 2 to 22, 24, 26 to 42, 44 and 45, Windows and POSIX. Phases 2 to 17 run in order; the steps of Phases 18 to 22 are ordered by what each reads, and those of Phases 24, 26 to 42, 44 and 45 come last, in that order (§5.4). |
| `experiments/resume_jobs.cmd` | Resumes the last compute chain after an interruption (Windows). |
| `jobs/` | The jobs that ran Phases 24, 26, 27, 28, 29, 30, 31 and 34, the run step of the intervals of Phase 36 (`phase36_inference.job.json`), the runs of its procedure built on the control function (`phase36_pcf`, `phase36_pcf_lf`, `phase36_formula`, `phase36_pcf_boot`, `phase36_enigh_formula`, `phase36_enigh_boot` and `phase36_enigh_size`, each a `.job.json`), the pilot and the laws of Phase 37 (`phase37_prep.job.json`) and its check, run and analysis (`phase37.job.json`), the development on its samples after the run (`phase37_cfdev`, `phase37_splinej`, `phase37_splineci`, each a `.job.json` with a `_chain.cmd`) its sensitivity study (`phase37_sens.job.json`, `phase37_sens_chain.cmd`) and the procedure with the searches run again (`phase37_seeds.job.json`, `phase37_seeds_chain.cmd`), of which all but the first wait for another job to end so that no more than three workers run, the laws of Phase 38 (`phase38_laws.job.json`, `phase38_laws_chain.cmd`), its check, run and analysis (`phase38_chain.cmd`, with its description `phase38.job.json.ended`, renamed when the job ended as failed so that it is not started again; §5.4, step 32) and the application of Phase 39 (`phase39.job.json`, `phase39_chain.cmd`, which waits for other jobs to end), the two parts of Phase 40 and Phase 41 (`phase40_dev`, `phase40_size`, `phase41`), the run of Phase 42 (`phase42_chain.cmd`, with its description `phase42.job.json.ended`, renamed when its application stopped on the seven shares) and the end of that run (`phase42_shares.job.json`, `phase42_shares_chain.cmd`: the seven shares, the report and the expectations; §5.4, step 36), the generation study of Phase 25 and the trial of Phase 26, so that an interruption costs only the unit in progress: for each, a `*.job.json` file (its name, the file whose existence means it finished, a text that identifies its processes, its chain) and a `.cmd` chain that runs the parts of the phase in order, retries the run when a worker dies and writes the done file at the end; `resume_all.ps1` starts every described job that is neither finished nor running, at logon or by hand (`jobs/README.md`, §5.4). Windows. |
| `paper/` | Four documents: the paper, `main.tex`, and its supplement, `supplement.tex` (the procedure built on the control function and its evaluation, Phase 37; sources `sections/cf-*.tex`), and the record of the earlier evaluations, `record.tex`, with its supplement, `record-supplement.tex` (the working paper of 19 December 2026, unchanged but for the title page). They share `preamble.tex`, `tables/`, `figures/` and `references.bib`; `build.cmd` and `build.sh` build `main.pdf`, `supplement.pdf`, `record.pdf` and `record-supplement.pdf` (§5.8); `make_review_copies.py` writes anonymous copies of the paper and its supplement. |
| `data/` | Not in git. The four public application files, downloaded by `experiments/fetch_data.py` (§2). `data/candidates/` has the three samples of Phase 39 and its development sample, each in a folder, placed there by hand (§2). |

---

## 2. Data availability and provenance

**Simulated data (README §12.1 to §12.4, §12.6 to §12.8, the simulated environments of §12.5, the confirmatory
evaluation of §12.11, the second evaluation of §12.13, the third of §12.14, the fourth of §12.15, the fifth of §12.16, the sixth of §12.17, the audits of §12.18, the re-analysis of §12.20, the replication of the sixth of §12.22 and the evaluations with several regressors of §12.23 and §12.24).** All samples are generated
by `symiv.dgp.simulate(design, law, n, seed)` from the designs D1 to D6 and D9 and the laws defined in `src/symiv/dgp/`
(README §8.1 and §8.2); the held-out designs D7 and D8 and the held-out laws are defined there too (`designs.py`, `laws.py`),
and `experiments/phase9.py` names which are held out (`HELD_DESIGNS`, `HELD_LAWS`),
and the twelve random laws of the confirmatory evaluation are drawn by `experiments/phase12.py --part laws` with a
fixed generator seed and stored in `experiments/phase12/laws.json`. No external data enter these sections. The draws use NumPy's `default_rng(seed)`; §3.4 says
what that guarantees. The analyses of Phase 13 (README §12.12) draw the samples of the Phase 12 runs again from
their seeds and read no data file. The laws of Phase 14 (README §12.13) are not in `src/symiv/dgp/`: five are
written in `experiments/phase14.py` and the other thirty-six are drawn by `experiments/phase14.py --part laws` with
two fixed generator seeds, and all forty-one are stored in `experiments/phase14/laws.json`; its two settings that
are not designs of Phase 12 are D1 with the parameters `pi = 0.3` and `het = 0.5` of `simulate`. The twelve laws
outside the class of Phase 15 (README §12.14) are not in `src/symiv/dgp/` either: four are written in
`experiments/phase15.py` and eight are drawn by `experiments/phase15.py --part laws` with one fixed generator seed,
and all twelve are stored in `experiments/phase15/laws.json`; its four textbook laws are those of `src/symiv/dgp/`,
and its settings are D1, D1 with `het = 0.5`, D9 and D2. `experiments/phase15_exploration.py` draws the samples of
the Phase 12 and Phase 14 runs again from their seeds and reads no data file; `experiments/phase15_enigh.py` reads
`data/enigh2022.csv` (below). Phase 16 (README §12.15) has no laws of its own: it reads the sixteen laws of Phase 15
from `experiments/phase15/laws.json` and `src/symiv/dgp/`, and its four cells, defined in `experiments/phase16.py`
(`CELLS`), are D1 at n = 8,000 (`strong8`), D1 with `het = 0.5` at n = 8,000 (`het8`), and D1 with `pi = 0.3` at
n = 2,000 (`medium2`) and at n = 8,000 (`medium8`).
The thirty-two laws outside the class of Phase 17 (README §12.16) are not in `src/symiv/dgp/` either: all are drawn
by `experiments/phase17.py --part laws` with one fixed generator seed and no screening, eight from each of four
families, and stored in `experiments/phase17/laws.json`; the script registers them under their names with the
prefix `p17_` when it is imported. Its four textbook laws are those of `src/symiv/dgp/`, and its seven cells,
defined in `experiments/phase17.py` (`CELLS`), are D1 (`strong`), D9, D7, D8, D1 with `het = 0.5` (`het`) and D2 at
n = 2,000, and D1 at n = 8,000 (`strong8`). `experiments/phase17_size.py` simulates the four textbook laws in D1,
D1 with `het = 0.5`, D2, D5, D7 and D9 at n = 2,000 and in D1 and D7 at n = 8,000, and reads no file.
`experiments/phase17_sensitivity.py` draws the samples of 320 runs of Phase 17 again from their seeds and reads
their fronts from `phase17/runs.jsonl`. `experiments/phase17_enigh.py` reads `data/enigh2022.csv` (below), of which
it uses, beyond the columns of the earlier ENIGH scripts, the expansion factor (`factor`), the number of members
(`tot_integ`) and the number of members under 18 (`menores`).
Twenty-eight of the thirty-two laws of Phase 18 (README §12.17) are not in `src/symiv/dgp/`: `experiments/phase18.py
--part laws` draws twenty laws outside the class (four from each of the families wave, step, level, bump and xwave;
generator seed 20261222) and eight random laws inside it (generator seed 20261223, with the generator and the
admissibility screen of the random laws of Phase 14) and stores them in `experiments/phase18/laws.json`; the script
registers them under their names with the prefix `p18_` when it is imported. The other four are the textbook laws of
`src/symiv/dgp/`. Its four cells, defined in `experiments/phase18.py`, are D1 (`strong`), D9 and D1 with `het = 0.5`
(`het`) at n = 2,000, and D1 at n = 8,000 (`strong8`). The units arm rescales the sample of the cell `strong` after it
is drawn (x and y multiplied by 100; x divided by its median and y standardized).
The scripts of Phase 19 (README §12.18) draw the samples of 216 runs of Phase 17 again from their seeds and read
their fronts and selections from `phase17/arms.jsonl` and `phase17/analysis.jsonl`; the size and power study of
`experiments/phase19_stat.py` simulates the four textbook laws in D1, D1 with `het = 0.5`, D2, D7 and a design
defined in that script and not in `src/symiv/dgp/` (`t3`: a sample of D1 whose structural error is divided by the
square root of an independent chi-square(3) draw, seeded by the sample's seed and 1903), at n = 2,000 and n = 8,000.
`experiments/phase21_reanalysis.py` (README §12.20) draws the samples of the 3,552 runs of Phases 12 and 14 to 17
again from their seeds, and `experiments/phase22_stable.py` (README §12.21) does so for the simulated records it
recomputes; its groups on the Engel curve read `data/enigh2022.csv`. `experiments/phase24.py` (README §12.22) has no
laws of its own: it registers the thirty-two laws of Phase 18 from `experiments/phase18/laws.json` and
`src/symiv/dgp/`, and draws each sample, and its fresh sample, by `symiv.dgp.simulate` with a seed derived from the
labels of the sample (§3.4); it reads no data file. `experiments/phase26.py` (README §12.23) draws its samples with
`symiv.dgp.multi.simulate_multi`, not `simulate`: d log-normal regressors, each with one standard-normal instrument
(first-stage R² of one half), instruments and first-stage shocks correlated 0.3 across regressors, a structural error
confounded with the sum of the first-stage shocks, and in the heteroskedastic cell that error scaled by a function of
the instruments (the record, `sec:lib-design`). Its 27 laws are not in `src/symiv/dgp/`: the fixed ones are written in
the script, the random ones and those outside the class are drawn by `--part laws` (generator seeds 20261211 and
20261212), and all are stored in `experiments/phase26/laws.json`. `experiments/phase27.py` (README §12.24) uses the
laws of d = 2 of that file and the same simulator with the first-stage coefficient 0.15, 0.25, 0.4 or 0.6. Both seed
the generator of each sample with the SHA-256 digest of its labels (§3.4) and read no data file; the trials of
Phase 25 call the same simulator, through `phase25_common.py`, on trial seed indices. `experiments/phase30.py`
(README §12.27) draws its samples with the same simulator, the laws of `phase26/laws.json` and its own seed tag, at
the default first-stage coefficient in its main cells and at 0.4 and 0.6 in its weak cells, and reads no data file;
`experiments/phase31.py` (README §12.28) does the same in the heteroskedastic cell of that simulator, with its own
seed tag; `experiments/phase33_explore.py` (README §12.30) draws the samples of Phases 26, 27, 30 and 31 again from
their seeds and 756 exploratory samples of its own with that simulator, and `experiments/phase34.py` (README §12.31)
its samples under five forms of the error with its own seed tags; both read the candidate records of the earlier
phases and no data file; `experiments/phase32_enigh2_distance.py` (README §12.29) draws nothing: it reads the run and analysis
records of Phase 28 and, through the functions of `phase28_enigh2.py`, the ENIGH file of that phase
(`data/enigh2022.csv`, below); `experiments/phase35_enigh2_extcf.py` (README §12.32) reads the same file, the run
records of Phase 28 and the records of Phase 32, generates the outcomes of its calibration from the first-step fits
on that file (`--part null`) and draws the 320 samples of its toy design with the generator of
`tests/test_multi_exog.py` (`--part toy`, no data file);
`experiments/phase29_candidates.py` (README §12.26) draws no new sample: it regenerates the samples of Phases 26 and
27 from their seeds and reads their run and analysis records. The scripts of Phase 36 (README §12.33) draw used
samples again from their seeds: `phase36_strength.py` and `phase36_listfirst.py` those of Phases 26, 27, 30, 31 and 34
(the second also those of Phases 17, 18 and 24), and `phase36_inference.py` 168 of those of Phases 26 and 27; the last
also draws 1,000 new samples and noise-free samples of 60,000 observations with the same simulator for its checks of
the variance formula and of the value to which a wrong form converges. Of the three only `phase36_strength.py --part
enigh` reads a data file, `data/enigh2022.csv`. The scripts of Phase 20 (README §12.19) read
the application files (below): `phase20_weighted.py`, `phase20_stability.py`, `phase20_exclusion.py`,
`phase20_uncertainty.py` and `phase20_figure.py` read `data/enigh2022.csv`, `phase20_rank.py` reads `data/ak91.dta`
and draws the samples of runs of Phases 4 and 5 again, and `phase20_oj.py` reads the two orange-juice files.

**Four public third-party files (README §12.5, §12.9, §12.10, §12.11, §12.14, §12.16, §12.19, §12.21, §12.25, §8.3).** All are downloaded by `python experiments/fetch_data.py`
into `data/` (git-ignored; needs the `apps` extra). None is redistributed with the repository: the Angrist–Krueger
file carries no licence statement, and the others are kept out for consistency and because their conversion is
scripted. The author has legitimate access to all four; they are public, need no registration or affiliation, and
contain no confidential information. The ENIGH microdata are published by INEGI under its terms of free use, which
ask for attribution; the orange-juice data are the Dominick's Finer Foods scanner data of the Kilts Center for
Marketing (University of Chicago Booth School of Business) as packaged in bayesm (licence GPL).

| File | Source | Content | Size and SHA-256 |
|---|---|---|---|
| `data/ak91.dta` | Angrist and Krueger (1991) 1980 Census extract as distributed on Angrist and Pischke's *Mastering 'Metrics* site: `https://www.masteringmetrics.com/wp-content/uploads/2015/02/ak91.dta` | 329,509 men born 1930–39; columns `lnw`, `s`, `yob`, `qob`, `sob` | 6,591,291 bytes; `e86e13e48a4241ab8ae5e3ff827cf2e07bf0a514f143ccfdf0a82d270a79a79e` |
| `data/np_0.70-5.tar.gz` | CRAN source tarball of the R package **np** 0.70-5 (licence GPL), `https://cran.r-project.org/src/contrib/np_0.70-5.tar.gz`, or `.../src/contrib/Archive/np/np_0.70-5.tar.gz` once a newer np is on CRAN | contains `np/data/Engel95.rda` | 1,612,910 bytes; `dc31f4e3f921eab2b60b15ca0d4cc378e24e315b8231658cd6f47ad29a818584` |
| `data/engel95.csv` | `Engel95.rda` read with pyreadr and written as CSV by `fetch_data.py` | Blundell, Chen and Kristensen's (2007) FES 1995 sample: 1,655 married couples; columns `food`, `catering`, `alcohol`, `fuel`, `motor`, `fares`, `leisure`, `logexp`, `logwages`, `nkids` | 277,955 bytes; `0177667861c981f33198d254acc7c21767a75c23f2a4e6e22878ea1b8206c764` |
| `data/enigh2022_ns_concentradohogar_csv.zip` | INEGI, Encuesta Nacional de Ingresos y Gastos de los Hogares 2022 (nueva serie), open microdata: `https://www.inegi.org.mx/contenidos/programas/enigh/nc/2022/microdatos/enigh2022_ns_concentradohogar_csv.zip` | the household summary table `concentradohogar.csv`, 90,102 households | 12,542,624 bytes; `d59914233c4fbac39034c90836c5e490c22f13a075218dc288e052d147fb5965` |
| `data/enigh2022.csv` | 28 columns of that table, written by `fetch_data.py` | identifiers (`folioviv`, `foliohog`), design (`upm`, `est_dis`, `factor`), household type and head (`clase_hog`, `edad_jefe`, …), `menores`, income (`ing_cor`, `ingtrab`, `sueldos`), `gasto_mon` and eleven expenditure categories | 13,623,851 bytes; `3950a4cbeffd1e67a4ce14abb949533752e45ec4765662093e16069ab7b45ab2` |
| `data/enigh2016.csv`, `enigh2018.csv`, `enigh2020.csv`, `enigh2024.csv` (Phase 45) | INEGI, Encuesta Nacional de Ingresos y Gastos de los Hogares (nueva serie), open microdata: the address of the 2022 file above with the year changed; downloaded by `experiments/fetch_waves.py`, which keeps the zip files beside them | the same 28 columns of the household summary table of each wave (70,311, 74,647, 89,006 and 91,414 households); the state of a household is the first two digits of `folioviv` | not redistributed; no checksum recorded (`fetch_waves.py --structure` prints the columns and the row count of each wave) |
| `data/inpc_cities.csv`, `data/inpc_state_wave.csv` (Phase 45) | INEGI, Índice Nacional de Precios al Consumidor: the export of the price-index application (no token or account; the series numbers are in `fetch_waves.py`, read from the application's structure by city on 30 December 2026). INEGI's documented API needs a personal token and is not used | monthly general and food indices of 55 cities, January 2016 to December 2024 (base second half of July 2018 = 100); per state and wave, the mean over August to November of the mean over the state's cities of the log index, over the 46 cities with a series from 2016 | not redistributed; no checksum recorded |
| `data/bayesm_3.1-7.tar.gz` | CRAN source tarball of the R package **bayesm** 3.1-7 (licence GPL ≥ 2), `https://cran.r-project.org/src/contrib/bayesm_3.1-7.tar.gz`, or `.../src/contrib/Archive/bayesm/bayesm_3.1-7.tar.gz` once a newer bayesm is on CRAN | contains `bayesm/data/orangeJuice.rda` | 2,221,868 bytes; `d207debbb7c6a4e37ed2b45336df156e454f3a214d90d24e1bca8a2ba8704999` |
| `data/orangejuice_yx.csv`, `data/orangejuice_storedemo.csv` | the two data frames of `orangeJuice.rda`, read with the Python package `rdata` (pyreadr does not read this file) and written as CSV by `fetch_data.py` | 106,139 store-product-weeks (`store`, `brand`, `week`, `logmove`, `constant`, `price1` … `price11`, `deal`, `feat`, `profit`); 83 stores with demographics | 17,398,954 bytes; `acbbae9b683ee1fba5d3baa43181ad3ba10376e57130ed750c4bcf0a23372774` and 16,256 bytes; `c2acbeb0b5ef56835ff22e74b06a43fddaa2c8d52e86ed0e58ebcb464b4c3682` |

If a URL has moved, obtain the same file from the source named above, place it in `data/` under the same name, and
compare its SHA-256 with the table (`sha256sum data/ak91.dta`, or `Get-FileHash data\ak91.dta` in PowerShell).
`fetch_data.py --np-version X` fetches another np version; the CSV checksum above applies to the Engel95 frame as
shipped in np 0.70-5, so after a version change compare the row count (1,655) and the columns instead;
`--bayesm-version X` does the same for bayesm. The Phase 10 scripts build their samples from these CSV files: the
ENIGH sample is selected in `phase10_enigh.load` (32,007 households), and the wholesale cost of the orange-juice
application is computed in `phase10_oj.load` as price × (1 − `profit`/100). `experiments/phase28_enigh2.py` calls
`phase10_enigh.load` and builds its two regressors from `gasto_mon` and `tot_integ` (per-capita expenditure in tens
of thousands of pesos, and household size) and its instruments from `sueldos` and `tot_integ`; it clusters by `upm`.

**Three public samples of household budgets, and a development sample (Phase 39; README §11).** `fetch_data.py` does not download them and none is redistributed with the repository. Each file is placed by hand in its own folder under `data/candidates/` (git-ignored), with the folder and file names of the table below; `experiments/phase39.py` reads them from there and stops with a message that names the first file it does not find. All four are public and need no registration or affiliation. The first is the file `data/engel95.csv` of the table above, copied into its folder. The other three are replication files in the Journal of Applied Econometrics Data Archive (ZBW Journal Data Archive): open the record, or the DOI, which leads to it, download the files named in the table and place them in the folder; see the archive record for the terms under which each is distributed. The site may ask a browser to pass a check before a download. The design of Phase 39 reads the first three data files; the fourth is its development sample, which only `--part trial` reads.

| File | Source | Content | Size and SHA-256 |
|---|---|---|---|
| `data/candidates/engel95_bck2007/engel95.csv` | a copy of `data/engel95.csv` above (`python experiments/fetch_data.py`, then copy the file): the data frame `Engel95` of the R package **np** 0.70-5 (licence GPL). Blundell, R., Chen, X. and Kristensen, D. (2007), "Semi-nonparametric IV estimation of shape-invariant Engel curves", *Econometrica* 75(6), 1613–1669 | British Family Expenditure Survey 1995: 1,655 couples; columns `food`, `catering`, `alcohol`, `fuel`, `motor`, `fares`, `leisure`, `logexp`, `logwages`, `nkids` | 277,955 bytes; `0177667861c981f33198d254acc7c21767a75c23f2a4e6e22878ea1b8206c764` |
| `data/candidates/engel_bdp1998/bdp-data.asc` (with `readme.bdp.txt`) | JAE Data Archive, record `https://journaldata.zbw.eu/dataset/c04d851e-c11e-4a68-a04a-c545343f1360`, data DOI `https://doi.org/10.15456/jae.2022314.0706676246`. Blundell, R., Duncan, A. and Pendakur, K. (1998), "Semiparametric estimation and consumer demand", *Journal of Applied Econometrics* 13(5), 435–461 | British Family Expenditure Surveys 1980–82: 1,519 households with one or two children; 10 space-separated columns without a header, `wfood`, `wfuel`, `wcloth`, `walc`, `wtrans`, `wother`, `totexp`, `income`, `age`, `nk`; total expenditure and income are rounded to 10 pounds | 170,130 bytes; `19981e452444cab2c30aff093c66fca10062f9931837453561cfdedcf3f9d7c8` (the readme: 1,596 bytes; `b2bb42f2e155e378e0143a8f1e588b925ab5bd574969dd3663946127015a9adf`) |
| `data/candidates/engel_shiw_bn2015/bn-data.csv` (with `readme.bn.txt`) | JAE Data Archive, record `https://journaldata.zbw.eu/dataset/c15c5e5f-6434-4387-9756-5b619162b849`, data DOI `https://doi.org/10.15456/jae.2022321.0720343684`. Battistin, E. and De Nadai, M. (2015), "Identification and estimation of Engel curves with endogenous and unobserved expenditures", *Journal of Applied Econometrics* 30(3), 487–508, doi:10.1002/jae.2349. Underlying survey: Bank of Italy, Survey on Household Income and Wealth 2010 | 2,311 households; columns `w`, `lx`, `lz`, `North`, `Center`, `South`, `nokids`, `onekid`, `morekids`; the instrument `lz` is the log of the average male wage of the region and population area (83 distinct values), not a household variable | 90,042 bytes; `83aabdcd74908cb2ffe007b715712681db46050e6e6ce5fb98b2b0823dae176d` (the readme: 1,457 bytes; `395d7b2f418e49fbf43720c08201a9af2bd6194ecd2fe0fc915e881bf0f92f46`) |
| `data/candidates/gasoline_hv2018/gasoline_demand.csv` (with `readme.hv.txt`); the development sample, not in the design | JAE Data Archive, record `https://journaldata.zbw.eu/dataset/f4e12051-e92d-492e-aee5-c941db1d9067`, data DOI `https://doi.org/10.15456/jae.2022326.0708845866`; the file at `https://journaldata.zbw.eu/dataset/f4e12051-e92d-492e-aee5-c941db1d9067/resource/fc04f805-ef78-4c5b-9ce5-a4f5872ba80b/download/gasoline_demand.csv`. Hoderlein, S. and Vanhems, A. (2018), "Estimating the distribution of welfare effects using quantiles", *Journal of Applied Econometrics* 33(1), 52–72, doi:10.1002/jae.2587. Underlying survey: 2001 National Household Travel Survey (US Department of Transportation) | 4,812 households; the program reads `log_q`, `log_p`, `distance_oil` and `state_fips` | 618,634 bytes; `207661558fd51da58773338facb522ea73ed0fb32741a9c4b8b489b07ef71589` (the readme: 1,113 bytes; `79a390361d8f23b4b6c3ffb73b1a4cc5ab37b3e95f0646396c9b8e426c812179`) |

The sizes and hashes are of the files as they were downloaded on 21 December 2026; compare them as above (`sha256sum data/candidates/engel_bdp1998/bdp-data.asc`, or `Get-FileHash`). The program reads the data files only; the readme files of the archive describe the columns. On the machine of the reported runs each folder also has a `SOURCE.txt` with the source, the DOI and the citation given here; it is not in the repository either. `phase39.py --part count` reads the three files of the design and fits nothing, so it checks that they are in place (§5.4, step 33).

---

## 3. Computational requirements

### 3.1 Software

| Component | Version used | How it is pinned |
|---|---|---|
| Python | 3.12.10 (64-bit) | `pyproject.toml` requires ≥ 3.10 |
| numpy, scipy, sympy, scikit-learn | 2.5.3, 1.18.1, 1.14.0, 1.9.1 | `replication/requirements-frozen.txt` |
| pysr, juliacall, juliapkg | 2.6.0, 0.9.36, 0.1.27 | same |
| matplotlib (figures), pandas and pyreadr (data files), pytest | 3.11.2, 3.0.6, 0.5.7, 9.1.1 | same |
| torch (DeepIV baseline, Phase 3 only) | 2.14.1+cpu | same; CPU build from `https://download.pytorch.org/whl/cpu` |
| Julia | 1.11.9 | installed by juliapkg into `.venv/julia_env/pyjuliapkg/` at the first `import pysr` |
| SymbolicRegression.jl | 2.5.1 | PySR 2.6.0 asks for `~2.5.0` and juliapkg resolves the newest 2.5.x; `replication/julia/Manifest.toml` records the exact tree |
| PythonCall.jl | 0.9.36 | pinned by juliacall |
| Operating system | Windows 11 Pro 10.0.26300 | the code is plain Python and runs on Linux and macOS; only the detached-job commands in §5.4 are platform-specific |

`pyproject.toml` declares lower bounds only. The frozen file reproduces the environment exactly; a newer environment
within those bounds is expected to work and to give the same downstream numbers, with the caveat on NumPy in §3.4.

**Pinning the Julia side exactly.** The reported results do not depend on it (the search is stochastic in any case,
and everything after the search is Python), but two mechanisms exist. (a) After the first `import pysr` has created
`.venv/julia_env/`, add a pin to the environment's own dependency file, which juliapkg always reads, and import again:

```
python -c "import juliapkg; juliapkg.add('SymbolicRegression', '8254be44-1295-4e6a-a16d-46603ac705cb', version='=2.5.1')"
python -c "import pysr"
```

The first line writes `.venv/julia_env/pyjuliapkg/juliapkg.json`; juliapkg re-resolves whenever a dependency file
changes, so the second line installs exactly 2.5.1. (b) Copy `replication/julia/Manifest.toml` over
`.venv/julia_env/Manifest.toml` and run
`.venv/julia_env/pyjuliapkg/install/bin/julia --project=.venv/julia_env -e "using Pkg; Pkg.instantiate()"`.
Mechanism (a) was checked against juliapkg's source and by writing the pin file to a scratch location; neither
mechanism was used for the reported runs, which took the versions juliapkg resolved on 2026-09-30.

### 3.2 Hardware used

One laptop: Intel Core i7-1165G7 (4 cores, 8 threads, 2.8 GHz), 32 GB RAM, SSD, no GPU. The analysis scripts use
8 worker processes (`--workers 8`); peak memory was not measured, and no step was memory-bound on this machine.
Disk: the 337 result files of the checksum list are 916 MB (916,168,558 bytes, as checked out on Windows; 95 MB of them are the records of Phases 26 and 27, 79 MB the Monte Carlo of Phase 42 and 139 MB the records of Phase 44, whose Monte Carlo is counted compressed, 46 MB, and is 175 MB unpacked; the Monte Carlo of Phase 41 is counted compressed, 20 MB, and is 121 MB unpacked), the data files and the archives they come from 55 MB; the virtual environment is 2.1 GB, of which Julia,
SymbolicRegression.jl and their compiled caches are 1.0 GB.

### 3.3 Runtime, as measured

Search times are the sums of the per-run times stored in the run records (`times` fields) or printed in the job
logs; wall times are from the log timestamps. "Shards" means two processes run side by side with
`PYTHON_JULIACALL_THREADS=4` each.

| Step | Runs | Compute time | As run |
|---|---|---|---|
| Phase 2, `phase2.py --part main` and `--part sensitivity` | 280 | 2.4 h of search (2.1 h symbolic IV, 0.2 h plain PySR) | one process, about 2 h + 45 min |
| Phase 3, `phase3.py` | 300 | 8.0 h summed over the 15 methods | two shards, about 4 h wall |
| Phase 4, `phase4.py --grid breadth nscale nomax cf` | 528 | 11.8 h of search | two shards, about 6 h wall |
| Phase 4, `phase4.py --grid headline` | 570 | 8.2 h of search | one process, 8 h 9 min wall |
| Phase 4, `phase4_analysis.py --workers 8` | 1,098 fronts | 3 h 22 min | 8 workers |
| Phase 4, `phase4_analysis.py --separation --workers 8` | 523 lines | about 25 min (measured on 2026-10-01; this step was not repeated after the change of statistic, §7) | 8 workers |
| Phase 5, `phase5_inference.py --workers 8` | 10,241 fits on 629 runs | 5 min | 8 workers |
| Phase 5, `phase5_split.py --workers 8` | 672 selections | 4 min | 8 workers |
| Phase 5, `phase5_identification.py --workers 8` | 630 | 41 min | 8 workers |
| Phase 5, `phase5_discrete.py` | 8 fits | 2 s | |
| Phase 6, `phase6_simulated.py` (search, analyze, report) | 140 | 20 min of search + 38 min of analysis | 8 workers for the analysis |
| Phase 6, `phase6_ak.py` | 2 instrument sets | 19 min | |
| Phase 6, `phase6_engel.py --data data/engel95.csv` | 21 | 13 min of search + 10 min of selection and tests (the 10 min measured with `--reanalyze` on the saved fronts) | |
| Phase 6, `phase6_engel.py --synthetic` | 1 | about 4 min | |
| Phase 7, `phase7_budget.py` (search, analyze, report) | 88 runs × 2 restarts, 352 analyses | 3 h 20 min of search + 3 h 8 min of analysis | 8 workers for the analysis |
| Phase 8, `phase8_commonscale.py --workers 8` | 1,050 saved Phase 4 runs, five statistics each | 1 h 46 min | 8 workers |
| Phase 8, `phase8_hetero.py --part search` | 360 | 3 h 3 min of search | one process |
| Phase 8, `phase8_hetero.py --part analyze --workers 8` | 360 | 37 min | 8 workers |
| Phase 8, `phase8_sandwich.py` | 360 runs regenerated from their seeds, no searches | 1 min | one process |
| Phase 9, `phase9.py --part search` | 930 | 4 h 7 min | two shards (`--shard 0 --of 2`, `--shard 1 --of 2`) with 4 Julia threads each, sharing the machine with the analysis below; one process takes longer |
| Phase 9, `phase9.py --part analyze` | 1,560 (the 930 and the 630 saved Phase 4 breadth runs) | about 5 h 20 min in three passes, the first two with 4 workers while the searches ran, the third with 8 | 4 to 8 workers |
| Phase 10, `phase10_enigh.py` | 24 | 2 h 19 min (searches, selection and tests; 2 to 16 min per run) | one process |
| Phase 10, `phase10_enigh.py --holdout` | 8 | 37 min | one process |
| Phase 10, `phase10_oj.py --part run` | 22 | 37 min | one process |
| Phase 10, `phase10_oj.py --part independence` | 22 runs × 3 forms refitted, no searches | 2 min | one process |
| Phase 11, `phase11_checks.py`, all parts | the 24 ENIGH and 22 orange-juice runs saved by Phase 10, no searches | about 2.6 h over the parts whose logs record a time: `optimizer` 44 min, `optimizer_set` with more starts 34 + 11 min, `bic` 18 min (ENIGH, the second of two passes) + 16 min (orange juice), `bic_verdicts` 20 min, `bic_ar` 9 min; `figure`, `critical`, `holdout` and the first pass of `optimizer_set` were not timed | one process per part |
| Phase 11, `phase11_arms.py --part compute --workers 3` | 1,560 saved Phase 9 runs, five candidate sets each | 5 h 2 min | 3 workers |
| Phase 11, `phase11_calibrated.py --part A` | 1,500 replications, three forms fitted and tested in each, no searches | 28.8 h summed over the replications (median 66 s) | three shards, about 9.6 h each |
| Phase 11, `phase11_calibrated.py --part B` | 60 runs of the whole method | 25.4 h summed over the runs (median 22 min, 11 to 61 min) | two shards with 4 Julia threads each, about 12.7 h each |
| Phase 11, `phase11_rerun.py --part p2` | 200 | 12.9 h summed over the units (about 236 s per unit) | two shards with 4 Julia threads each, about 6.5 h each |
| Phase 11, `phase11_rerun.py --part p3` | 300 | 19.8 h summed over the units (about 238 s per unit) | the same two shards, after part p2 |
| Phase 11, `phase11_oj.py --part run` | 22 | 42 min (median 98 s per run) | one process, 4 Julia threads |
| Phase 12, `phase12.py --part laws` | 12 laws kept of 1,715 trees drawn | seconds; not recorded | one process |
| Phase 12, `phase12.py --part search` | 748 (a plain and a distilled search each) | 4.7 h of search summed over the runs (2.3 h plain, 2.3 h distilled; medians 10.7 s and 11.2 s) | one process, 4 h 41 min of wall time, while the two steps below ran on the same machine |
| Phase 12, `phase12.py --part compute` | 748 saved searches, six candidate sets each | 13.9 h summed over the runs (11.8 h scoring the candidates, 2.1 h the report of the method; medians 40 s and 9 s) | two passes: 295 runs in 3 h 8 min while the searches ran (number of workers not recorded), then 453 runs in 1 h 18 min with 6 workers |
| Phase 12, `phase12_inference.py` | 688 runs (686 estimated, 2 numerical failures) | about 1 min, from the file timestamps; the log has no times | 6 workers |
| Phase 12, `phase12_oracle.py` | 6 cells × 150 samples | about 2 min according to the script's own note; not recorded in a log | one process |
| Phase 12, `phase12_enigh.py` | 7 variants of the food-at-home run, no searches | 1 h 18 min (3.5 to 29 min per variant) | one process, alongside the searches |
| Phase 12, `phase12_apps.py --part run --workers 5` | 137 tasks (21 FES, 24 ENIGH, 8 hold-out, 22 orange juice, 2 Angrist–Krueger, 60 calibrated), no searches | 8.3 h summed over the tasks (calibrated 6.2 h, ENIGH 1.5 h, Angrist–Krueger 18 min, orange juice 10 min, FES 5 min, hold-out 2 min) | 5 workers, 1 h 41 min of wall time |
| Phase 12, `phase12_ak.py` | 2 instrument sets, one plain search | 12 min, of which 2.9 min of search | one process |
| Phase 12, `phase11_checks.py --part figure` (the figure again, with the method's selection) | 1 | not recorded | one process |
| Phase 13, `phase13_decomp.py` | the 688 one-regressor rows of `phase12/arms.jsonl`, counted | seconds | one process |
| Phase 13, `phase13_band.py`, then `--variant Jplus2` and `--variant J10` | 688 runs each, no searches | about a minute each | 3 workers for the first, 2 for the variants |
| Phase 13, `phase13_untrimmed.py --workers 2` | 688 reports computed again, no searches | 51 min of wall time (3,048 s) | 2 workers |
| Phase 13, `phase13_selfcheck.py --workers 2` | 688 runs, three fits of the selected form each, no searches | 5.5 min summed over the runs (the `secs` fields of the records); the wall time was not logged, and the script's note says about 10 minutes | 2 workers |
| Phase 13, `phase13_poolreport.py --workers 2` | 688 reports for the pool (a median of 35 candidates), no searches | 1 h 49 min of wall time (6,518 s) | 2 workers, while two other jobs ran on the same machine |
| Phase 13, `phase13_plainsr.py` | 748 formulas scored, no searches | about 2 min | one process |
| Phase 13, `phase13_formulaband.py --workers 2` | 688 bands (a median of 10 s per run), no searches | 1 h 1 min of wall time (3,675 s) | 2 workers, while two other jobs ran on the same machine |
| Phase 13, `phase13_weight.py` | the candidates of the 688 one-regressor rows of `phase12/arms.jsonl`, selected again at five weights | seconds | one process |
| Phase 13, `phase13_reruns.py --workers 2` | 152 runs × 3 repetitions = 456 plain searches, each scored as the method | 3.2 hours (11,640 s) | 2 workers with 2 Julia threads each |
| Phase 13, `phase13_fullset.py --workers 2` | 688 runs: the accepted constants of every accepted form sampled (a median of 16 s per run), with the grid benchmark on 152 of them; no searches | 1 h 38 min of wall time (5,892 s) | 2 workers, while other Phase 13 jobs ran on the same machine |
| Phase 13, `phase13_conditions.py --part conditions --workers 2` | 688 runs, no searches | 2.3 min of wall time (138 s) | 2 workers |
| Phase 13, `phase13_conditions.py --part unguarded --workers 2` | 688 reports computed again without the guards, no searches | 1 h 1 min of wall time (3,661 s) | 2 workers, while other Phase 13 jobs ran on the same machine |
| Phase 13, `phase13_guards.py` | 12 runs, three reports each, no searches | about 10 min according to the script's own note; not recorded in a log | one process |
| Phase 13, `phase13_union.py --workers 2` | 152 pooled candidate sets scored (a median of 55 s per run), no searches | 1 h 4 min of wall time (3,820 s) for 137 of the 152 runs; the first 15 were computed in an earlier invocation whose time was not logged; about 1 h 10 min for all | 2 workers, while other jobs ran on the same machine |
| Phase 14, `phase14.py --part laws` | 30 random laws kept of 31,404 trees drawn; the six smooth laws | 27 min, from the timestamps of the log | 4 workers (fixed in the script) |
| Phase 14, `phase14.py --part run --workers 3` | 708 plain searches, each scored as the method | 5.0 h | 3 workers with 2 Julia threads each |
| Phase 14, `phase14.py --part analyse --workers 3` | 708 runs: the other estimates, the fresh sample, the derivative and the bands; no searches | 1 h 12 min | 3 workers |
| Phase 14, `phase14_tables.py` | the 41 laws of `phase14/laws.json` | seconds | one process |
| Phase 15, `phase15.py --part laws` | 12 laws written: 4 fixed and 8 drawn, no screening | seconds; not recorded | one process |
| Phase 15, `phase15.py --part run --workers 3` | 512 plain searches, each scored as the method | 3 h 34 min (12,850 s from the start to the last record, in the log) | 3 workers with 2 Julia threads each, on a machine in use |
| Phase 15, `phase15.py --part analyse --workers 3` | 512 runs: the reduced-form check, the error of the method and of the sieve curve; no searches | 14 s, from the timestamps of the log | 3 workers |
| Phase 15, `phase15.py --part report`, `phase15_tables.py` | the 512 rows of `phase15/analysis.jsonl`; the 12 laws of `phase15/laws.json` | seconds | one process |
| Phase 15, `phase15_exploration.py --workers 3` | the 1,396 one-regressor runs of Phases 12 and 14 (688 and 708): the check on the saved selections; no searches | 57 s | 3 workers |
| Phase 15, `phase15_enigh.py` | 24 ENIGH cells × 2 selections; no searches | 28 s | one process |
| Phase 16, `phase16.py --part run --workers 3` | 384 plain searches, each scored as the method (288 runs at n = 8,000, in three cells, and 96 at n = 2,000) | 4 h 18 min (15,467 s from the start to the last record, in the log) | 3 workers with 2 Julia threads each, on a machine in use by another job |
| Phase 16, `phase16.py --part analyse --workers 3` | 384 runs: the reduced-form check, the error of the method and of the sieve curve; no searches | 47 s, from the timestamps of the log | 3 workers |
| Phase 16, `phase16.py --part report`, `phase16_tables.py` | the 384 rows of `phase16/analysis.jsonl` | seconds | one process |
| Phase 17, `phase17.py --part laws` | 32 laws drawn, no screening | seconds; not recorded | one process |
| Phase 17, `phase17.py --part run --workers 3` | 1,420 runs, each with a plain search scored as the method (1,120 on the laws outside the class and 140 on the textbook laws in seven cells, one of them at n = 8,000; 160 second searches of one cell), and a distilled search with the six candidate sets of Phase 12 in 320 of them: 1,740 searches | 15.0 h (53,933 s from the start to the last record, in the log; from 16:01:03 on 8 December to 06:59:57 on 9 December). Summed over the runs: 21.0 h of search (17.6 h plain, 3.4 h distilled; the `times` fields of `runs.jsonl`) and 23.9 h of scoring (19.9 h for the candidates, 4.0 h for the report; the `secs` fields of `arms.jsonl`) | 3 workers with 2 Julia threads each, while the size study and, for its first 45 minutes, the ENIGH study ran on the same machine |
| Phase 17, `phase17.py --part analyse --workers 3` | 1,420 runs: the reduced-form check, the errors of the method, of the four baselines and of the other candidate sets in the sample, on a fresh sample and for the derivative, the best candidate, the verdict over the whole accepted set; no searches | 8 h 23 min (07:00:04 to 15:23:34 on 9 December, in the log); 25.1 h summed over the runs (the `secs` fields), with a median of 6.6 min per run at n = 8,000, where kernel IV takes most of the time | 3 workers |
| Phase 17, `phase17.py --part report`, `phase17_tables.py` | the 1,420 rows of `phase17/analysis.jsonl`; the 32 laws of `phase17/laws.json`; `size.md`, `sensitivity.md`, `enigh_use.md` | seconds (the report draws the samples of the 160 pairs of the second search again) | one process |
| Phase 17, `phase17_size.py --part run --workers 1` | 16,000 samples (8 designs × 4 laws × 500), four variants of two statistics each; no searches | 8 h 23 min (30,186 s, in the log; 16:01:03 on 8 December to 00:24:09 on 9 December) | 1 worker, while the searches of Phase 17 ran on the same machine with 3 workers; the example in the script's docstring shows 2 |
| Phase 17, `phase17_sensitivity.py --part run --workers 3` | 320 saved fronts × 8 variants = 2,560 scorings with their reports and checks; no searches | 1 h 30 min (15:23:45 to 16:53:58 on 9 December, in the log); 4.5 h summed over the scorings (the `secs` fields) | 3 workers |
| Phase 17, `phase17_size.py --part report`, `phase17_sensitivity.py --part report` | the 640 blocks of `size.jsonl`; the 2,560 rows of `sensitivity.jsonl` | seconds; under a minute for the second, which draws the 320 samples again | one process |
| Phase 17, `phase17_enigh.py --part search` | 3 plain searches, one per household composition | 4 min (233 s, 12 s and 8 s of search; 16:08:35 to 16:12:49 on 8 December, in the log) | one process, while the searches of Phase 17 and the size study ran |
| Phase 17, `phase17_enigh.py --part analyse`, `--part report` | 8 cells (4 samples × 2 weightings): selection, report, check, functionals, and a cluster bootstrap of 200 replications each; no searches | 33 min (2,001 s, the sum of the timings at the end of `enigh_use.md`: 10.5 min of analysis and 14.3 min of bootstrap for the two cells of all households, 8.6 min for the six others); seconds for the report | one process, while the same two jobs ran |
| Phase 18, `phase18.py --part laws` | 28 laws drawn (20 outside the class, 8 inside it); 15,896 trees tried (the field `tried` of `laws.json`) | 73 minutes according to the script's docstring; no log was kept | 3 workers, by the same docstring |
| Phase 18, `phase18.py --part run --workers 3` | 512 samples (32 laws × 4 cells × 4 seeds, 128 of them at n = 8,000); 2,560 searches (three squared-error searches on every sample, a moment-loss search and two distilled searches on 256, two searches on rescaled data on 128); 5,056 candidate sets scored | 28.0 h (from 20:27:52 on 9 December to 00:28:03 on 11 December, in the log). Summed over the records: 50.3 h of search (the `secs` fields of `runs.jsonl`) and 33.6 h of scoring (the `secs` fields of `arms.jsonl`) | 3 workers with 2 Julia threads each, while the audit and the whole-set step of Phase 19 and the steps of Phase 20 ran on the same machine |
| Phase 18, `phase18.py --part analyse --workers 3` | 512 samples: the six baselines, the errors of every candidate set and standalone estimator in the sample, on a fresh sample and for the derivative, the verdict over the whole accepted set, the stability of the three searches; no searches | 68 min (00:28:08 to 01:36:09 on 11 December, in the log); 3.3 h summed over the samples (the `secs` fields) | 3 workers |
| Phase 18, `phase18.py --part report` | the 512 rows of `analysis.jsonl` and of `arms.jsonl`, the 2,560 of `runs.jsonl` | not recorded | one process |
| Phase 18, `phase18_expectations.py --part stable` | 512 samples: the reduced-form check of the selections of `p3`, `c1`, `c2` and `c3` with the stable version; no searches | 74 s (the script's own count) | one process |
| Phase 18, `phase18_expectations.py --part report`, `phase18_byseed.py` | the records of Phase 18; for the second, also `arms.jsonl` of Phases 12 and 14 to 17 | not recorded | one process |
| Phase 19, `phase19_stat.py --part sets` | 216 saved runs of Phase 17, the report under three statistics; no searches | 1 h 1 min (19:02:32 to 20:03:03 on 9 December, in the log); 2.0 h summed over the runs (the `secs` fields) | the number of workers is not in the log; the script's default is 3 |
| Phase 19, `phase19_stat.py --part size` | 4,800 samples in 960 blocks of 5 (5 designs × 4 laws; 200 samples at n = 2,000 with K = 7, 13, 26 and 40 at n = 8,000 with K = 13, 20), three statistics each, the power part on 240 of them; no searches | 5 h 17 min (19,016 s; 20:03:12 on 9 December to 01:20:08 on 10 December, in the log); 10.56 worker-hours according to `stat.md` | as above |
| Phase 19, `phase19_fullset.py --part run` | 216 saved runs: the accepted constants of every form of the set sampled, and the functionals; no searches | 3 h 34 min (23:58:15 on 9 December to 03:32:16 on 10 December, in the log); 3.56 worker-hours according to `fullset.md` | as above; it ran next to the audit and to the searches of Phase 18 |
| Phase 19, `phase19_audit.py --part run` | 216 saved runs, 4,308 candidates: the S statistic minimized again with a larger search over the constants; no searches | 7 h 58 min (23:59:29 on 9 December to 07:57:57 on 10 December, in the log); 15.89 worker-hours according to `audit.md`, with a median of 253 s per run | as above |
| Phase 19, the three `--part report` steps | the records above | not recorded | one process |
| Phase 20, `phase20_weighted.py --part search`, then `--part run --only analyse boot:UW` | one weighted search on the ENIGH sample; four analyses (the search and the tests each weighted or not) and two bootstraps of 200 replications; | 385 s of search; 321 s and 322 s for the two analyses of the weighted front and 831 s and 838 s for the two bootstraps (the `seconds` fields of `weighted.jsonl`) | the number of workers is not in the records |
| Phase 20, `phase20_stability.py --part search`, then `--part run` | five searches on the ENIGH sample; seven units (the analysis of each front, the analysis of the pooled set, the comparison) | 350, 53, 28, 31 and 33 s of search; 845, 977, 313, 295 and 287 s for the five analyses, 680 s for the pooled set and 2 s for the comparison | as above |
| Phase 20, `phase20_exclusion.py --part run`, then `--part quad --only lin:-1 lin:-2 sq:+1 sq:+2` | 17 units (two shapes of the violation × nine sizes, one of them zero and shared); 4 units with the quadratic form added; no searches | 117 minutes for the 17 units according to `exclusion.md` (median 347 s); 306 s for the four | as above |
| Phase 20, `phase20_uncertainty.py --part run` | 64 units (for each of 4 samples × 2 weightings: the bootstrap of the alternative estimates, the ranges over the forms of the set, the sieve with its dimension chosen in each bootstrap sample; and 40 for the pooled set of five searches, 8 forms × 5: the starts and the two ends of the range of two functionals); no searches | 5.9 h summed over the 69 rows of `uncertainty.jsonl` (the 64 units and 5 trial units with fewer replications), of which 152 minutes for the ranges of the pooled set | as above |
| Phase 20, `phase20_rank.py --part run` | 66 units: 2 on the Angrist–Krueger data, 4 on the demonstration of `phase5_discrete.py`, the 60 saved runs of design D4 (a four-point instrument); no searches | 24.5 minutes according to `rank.md` (median 23 s per unit) | as above |
| Phase 20, `phase20_oj.py --part run`, then `--part audit` | 110 units (11 products × 2 sets of controls × 5 covariance estimators); 20 units of the audit; no searches | 87 minutes according to `oj.md`; 216 s for the audit | as above |
| Phase 20, `phase20_domain.py --part run`, `phase20_figure.py --part figure`, the `--part report` steps | 420 formulas checked; one figure | seconds for the domain check; the others not recorded | one process |
| Phase 21, `phase21_reanalysis.py --part metrics` | the 3,552 saved runs of Phases 12 and 14 to 17: errors, distances and the check for the method and for the templates alone; no searches | 335 s (18:05:42 to 18:11:17 on 9 December, in `phase21/metrics.log`); 15.2 min summed over the runs | the number of workers is not in the log; the script's default is 3 |
| Phase 21, `phase21_reanalysis.py --part tplreport` | the same 3,552 runs: the report for the templates alone; no searches | 5 h 37 min (20,229 s; 18:19:51 to 23:57:00 on 9 December, in the log); 11.2 h summed over the runs | as above |
| Phase 21, `phase21_reanalysis.py --part check`, `--part verify`, `--part report`; `phase21_chronology.py` | the records above; the git history | not recorded | one process |
| Phase 22, `phase22_checks/defect_a_cf_deviation.py --part run` | the 1,420 runs of Phase 17, the check as saved, as coded and stable; no searches | 481 s for 720 rows and 428 s for 700, in two invocations with the default budget of 480 s | one process |
| Phase 22, `phase22_checks/defect_b_ar_pinv.py`, its five parts | 22 saved intervals of Phase 13, 32 blocks of the size study and 16 runs of Phase 17 recomputed | not recorded; each invocation stops at its budget (default 420 s) | one process |
| Phase 22, `phase22_stable.py --part run` | 9,911 computations of the check on saved selections, in eleven groups | 22 min summed over the rows (1,330 s, the `secs` fields); the wall time over the invocations was not recorded | one process, relaunched until every group is complete (default budget 480 s) |
| Phase 24, `phase24.py --part check` | the 5,760 derived seeds (1,152 samples, 1,152 fresh samples, 3,456 searches); the 2,304 samples drawn and compared; no searches | not recorded; the file was written before the specification was committed | one process |
| Phase 24, `phase24.py --part run --workers 2` | 1,152 samples (32 laws × 3 cells × 12 seed indices, all at n = 2,000); 3,456 searches (`s1`, `s2`, `s3` on every sample); 5,040 candidate sets scored | 36.6 h of wall time in three invocations, from 08:40:46 on 11 December to 22:42:21 on 12 December, in the log: the first stopped after 38 samples when a worker process terminated, the second ended at 14:51:58 on 11 December without a message in the log, and the third, started at 16:09:58, resumed from the records. Summed over the records: 44.3 h of search (the `secs` fields of `runs.jsonl`) and 28.9 h of scoring (the `secs` fields of `arms.jsonl`) | 2 workers, on a machine that ran other jobs |
| Phase 24, `phase24.py --part analyse --workers 2` | 1,152 samples: the five baselines, the errors of every set and estimator in the sample, on a fresh sample, for the derivative and over the central 80% of x, the elasticity at the quartiles of x, the stable check; no searches | 34 min (22:42:38 to 23:16:43 on 12 December, in the log); 1.1 h summed over the samples (the `secs` fields) | 2 workers |
| Phase 24, `phase24.py --part report`, `--part expectations` | the 1,152 rows of `analysis.jsonl` and of `arms.jsonl`, the 3,456 of `runs.jsonl` | 50 s for the two together, from the end of the analysis to the end of the chain that ran them (23:16:43 to 23:17:33 on 12 December) | one process |
| Phase 26, `phase26.py --part laws` | the 27 laws: the fixed laws tested against the library and the templates, random laws drawn until two per d pass the screens, the laws outside the class | 70.5 min: 887 s for d = 1, 1,044 s for d = 2 and 2,300 s for d = 3, in `phase26/logs/laws.log` (11 December, before the specification was committed) | one process |
| Phase 26, `phase26.py --part check` | the 3,888 hashed seeds (1,944 samples and their fresh samples) and the 13,608 derived seeds; the 3,888 samples drawn and compared; no searches | about 30 s (28 s and 31 s from the start of the job's chain to the start of the run, in its two starts on 12 December) | one process |
| Phase 26, `phase26.py --part run --workers 4` | 1,944 samples (9 laws × 6 cells × 12 seed indices for each of d = 1, 2, 3); 7,776 searches (three on the first step for every sample, three on y for the 648 samples at n = 1,000); the candidate sets of P, T, LT, ST, O and the oracle scored | 74.4 h of wall time in two sessions, from `phase26/logs/run.log`: 22.2 h with 3 workers (from 01:05:32 on 12 December; 376 samples, the last logged at 80,025 s) and, after the job was restarted, 52.2 h with 4 workers (from 23:21:03 on 12 December to 03:30:50 on 15 December; 1,568 samples, 187,787 s). The `run_secs` of the 1,944 records sum to 989,487 s (274.9 worker-hours): 645,914 s (179.4 h) in the 7,776 searches and 343,573 s (95.4 h) in the first step, the library, the refits, the selections and the reports | 3 workers until 23:20 on 12 December, then 4, on a machine that ran other jobs |
| Phase 26, `phase26.py --part analyse --workers 4`, `--part report`, `--part figures`, `--part expectations` | 1,944 samples: the baselines and the errors of every arm and baseline; no searches | 40.5 min for the analysis (03:30:58 to 04:11:29 on 15 December in `analyse.log`; the `analysis_secs` of the records sum to 9,697 s, 2.7 worker-hours); about 12 s for the report, the figures and the scoring of the expectations together (the job wrote their outputs at 04:11:34, 04:11:39 and 04:11:42; their logs carry no times) | 4 workers for the analysis |
| Phase 27, `phase27.py --part check` | the 864 hashed seeds of its samples and fresh samples, the 216 of the point π = 1 and the 1,728 derived seeds; the samples drawn and compared; no searches | about 5 s in the job's chain (from its start at 04:15:48 on 15 December to the first line of the run log at 04:15:53); the run before the specification was committed was not timed | one process |
| Phase 27, `phase27.py --part run --workers 4` (two passes), `--part analyse --workers 4`, `--part report`, `--part figures`, `--part expectations` | 432 samples (9 laws × 4 levels of the first-stage coefficient × 12 seed indices, d = 2, n = 1,000); 1,296 searches; the candidate sets of P, T, LT, ST and the oracle scored; the baselines and errors | 11.2 h for the run (04:15:53 to 15:26:56 on 15 December in `phase27/logs/run.log`, 40,263 s to the last sample; the second pass found every sample done and ended within the second); the `run_secs` of the 432 records sum to 160,637 s (44.6 worker-hours): 110,002 s (30.6 h) in the 1,296 searches and 50,635 s (14.1 h) in the rest. 8.0 min for the analysis (15:27:03 to 15:35:03; `analysis_secs` sum to 1,905 s); about 12 s for the report, the figures and the scoring of the expectations together (outputs written at 15:35:07, 15:35:12 and 15:35:15) | 4 workers |
| Phase 28, `phase28_enigh2.py --part count` | the design printed: the sample, the regressors and instruments, the halves, the 24 run units and 16 analysis units, the 97 derived seeds; writes nothing | 36 s from the start of the job's chain (11:36:00 on 13 December) to the start of the run, in the logs | one process |
| Phase 28, `phase28_enigh2.py --part run --workers 1` | 24 units (8 shares on all households and on each half of the sampling units); 72 searches (three on the first step for every unit); every candidate refitted, P's selection and the arms T, LT and ST on every unit; the identification report on the 8 whole-sample units | 14.4 h of wall time in one invocation, from 11:36:36 on 13 December to 01:58:50 on 14 December, in the log. Summed over the records (the `run_secs` fields): 14.4 h, of which 2.1 h of search (the `secs` fields of the searches) and 8.9 h of identification reports (`report_secs`); 4,224 to 6,745 s per whole-sample unit and 298 to 1,069 s per half | 1 worker, next to the run of Phase 26 on 4 workers |
| Phase 28, `phase28_enigh2.py --part analyse --workers 1`, `--part report` | 16 units: on all households the baselines and the functionals of every estimator and of the forms not rejected; for the halves the baselines on each half and the Anderson–Rubin statistics on the other; no searches | 9 min for the analysis (01:58:57 to 02:07:56 on 14 December, in the log; 27 to 44 s per unit) and 9 s for the report (to the done file of the chain at 02:08:05) | 1 worker |
| Phase 28, `phase28_tables.py`, `phase28_figure.py` | the 24 run and 16 analysis records; no data | not recorded | one process |
| Phase 29, `phase29_candidates.py --part records --workers 3` | the 2,376 samples of Phases 26 and 27 drawn again; the first step and the sieve fitted; the errors and the distances of every candidate of P; no searches and no refits | 1.67 h for 2,364 samples (6,011 s, 17:13:57 to 18:54:08 on 15 December, in `phase29/logs/records.log`); the other 12 were written before by an earlier call that was not timed | 3 workers |
| Phase 29, `phase29_candidates.py --part verify --limit 12` | 12 samples spread over the two designs: every candidate refitted from the saved fronts (`symiv.fit_p`) and compared with the run record; no searches | 294 s (17:06:38 to 17:11:32 on 15 December, in `phase29/logs/verify.log`) | 3 workers |
| Phase 29, `phase29_rules.py` | the candidate records; prints the tables of the exploration | not recorded (under a minute) | one process |
| Phase 30, `phase30.py --part check` | the 1,606 hashed seeds and 3,212 derived seeds of its design and trial against one another and against those of Phases 26 and 27; the 1,584 samples and fresh samples drawn and compared, with the 4,752 of Phases 26 and 27 drawn again; no searches | about 25 s (from the start of the job's chain at 22:29:01 on 15 December to the writing of `draws_check.md` at 22:29:26) | one process |
| Phase 30, `phase30.py --part run --workers 3` | 792 samples (648 in the main cells, 144 in the weak cells); 2,376 searches (three on the first step for every sample); for each sample the run of Phase 26 (the candidate sets of P, T, LT, ST and the oracle scored, the report), its analysis (the baselines and the errors) and the candidate record of Phase 29 | 21.8 h of wall time in one pass, from 22:29:30 on 15 December to 20:15:02 on 16 December in `phase30/logs/run.log` (78,332 s to the last sample). The `run_secs` of the 792 run records sum to 62.7 worker-hours, 38.8 of them in the 2,376 searches; the `analysis_secs` of the analysis records to 1.2 and the `secs` of the candidate records to 1.4 | 3 workers |
| Phase 30, `phase30.py --part analysis` | the 792 candidate records: the selections, the verdicts, the tables and the seven expectations; no searches | about 5 s (from the end of the run at 20:15:02 to the done file of the chain at 20:15:07) | one process |
| Phase 31, `phase31.py --part check` | the 444 hashed seeds and 888 derived seeds of its design and trial against one another and against those of Phases 26, 27 and 30; the 432 samples and fresh samples drawn and compared, with the 6,336 of Phases 26, 27 and 30 drawn again; the heteroskedasticity of the draws; no searches | about 25 s (from the start of the job's chain at 13:59:30 on 17 December to the writing of `draws_check.md` at 13:59:55) | one process |
| Phase 31, `phase31.py --part run --workers 3` | 216 samples of the heteroskedastic cell at n = 1,000 (72 for each d); 648 searches (three on the first step for every sample); for each sample the run of Phase 26, its analysis and the candidate record of Phase 29, by the loop of Phase 30 | 8.7 h of wall time in one pass, from 13:59:59 to 22:44:37 on 17 December in `phase31/logs/run.log` (31,478 s to the last sample). The `run_secs` of the 216 run records sum to 25.4 worker-hours, 17.1 of them in the 648 searches; the `analysis_secs` of the analysis records to 0.3 and the `secs` of the candidate records to 0.4 | 3 workers |
| Phase 31, `phase31.py --part analysis` | the 216 candidate records: the selections, the verdicts, the tables and the five expectations; no searches | about 7 s (from the end of the run at 22:44:37 to the done file of the chain at 22:44:44) | one process |
| Phase 32, `phase32_enigh2_distance.py --part records` | post hoc; the 24 runs of Phase 28: the first step refitted, the distance of every saved candidate, the two selections, the verdict, the functionals and the hold-out statistics; no searches and no candidate set refitted | 95 s (the sum of the `secs` of the 24 records, 4 to 6 s each; on 18 December; no log was kept) | one process |
| Phase 32, `phase32_enigh2_distance.py --part report` | the 24 records: `summary.md` | not recorded (seconds) | one process |
| Phase 33, `phase33_explore.py --part diag --workers 2` | exploratory, on used samples; the 3,384 samples with a candidate record in Phases 29, 30 and 31 drawn again from their seeds: the first step and the sieve refitted and checked against the record, the diagnostics, the extended control functions and the distance of every candidate from each; no searches | about 50 min of wall time, as the docstring of the script states (no log was kept); the `secs` of the 3,384 records sum to 4,895 s (1.4 worker-hours; 0.5 to 4 s each) | 2 workers, on a machine that ran other jobs |
| Phase 33, `phase33_explore.py --part lm2 --workers 2` | the same 3,384 samples drawn again: the statistic LM2 of each; no searches | about 12 min, as the docstring states (no log was kept; the records hold no time) | 2 workers |
| Phase 33, `phase33_explore.py --part nonpar --workers 2` | 756 exploratory draws at n = 1,000 (27 laws, 4 seed indices, 7 forms of the error): the first step, the sieve, the two tests and the two extended control functions; no formula and no searches | not recorded | 2 workers |
| Phase 33, `phase33_explore.py --part rules` | the candidate records of Phases 29, 30 and 31 with the records of the three parts above: the 21 rules, their grids and the tables of `exploratory.md` | not recorded | one process |
| Phase 34, `phase34.py --part exploratory` | not evidence; 810 exploratory draws (first step only) and the 1,080 used candidate records at n = 1,000, scored with the expectation functions; no searches | not recorded (run before the specification was committed; no log was kept) | one process |
| Phase 34, `phase34.py --part check` | the 5,373 hashed seeds and 6,681 derived seeds of its design, trial and exploratory draws against one another and against those of Phases 26, 27, 30, 31 and 33; the 4,536 samples and fresh samples drawn and compared, with 7,686 earlier ones drawn again; the error of each form; no searches | about 57 s (from the start of the job's chain at 02:44:38 on 18 December to the writing of `draws_check.md` at 02:45:35) | one process |
| Phase 34, `phase34.py --part runN --workers 3` | Part N: 3,240 samples (648 for each of the five forms of the error); for each the first step, LM2 and the extended control function; no formula and no searches | 488 s of wall time in one pass, from 02:45:39 to 02:53:47 on 18 December in `phase34/logs/runN.log`. The `secs` of the 3,240 records sum to 0.4 worker-hours | 3 workers |
| Phase 34, `phase34.py --part run --workers 3` | Part F: 648 samples at n = 1,000 (216 in each of the three cells); 1,944 searches (three on the unextended first step for every sample); for each sample the run of Phase 26, its analysis and the candidate record of Phase 29, by the loop of Phase 30, and then LM2, the extended control function and the distance of every candidate from it | 25.0 h of wall time in one pass, from 02:53:52 on 18 December to 03:55:57 on 19 December in `phase34/logs/run.log` (90,125 s to the last sample). The `run_secs` of the 648 run records sum to 72.5 worker-hours, 49.3 of them in the 1,944 searches; the `analysis_secs` of the analysis records to 1.0, the `secs` of the candidate records to 1.3 and those of their `ext` to 0.2 | 3 workers |
| Phase 34, `phase34.py --part analysis` | the 3,240 records of Part N and the 648 candidate records of Part F: the tables and the thirteen expectations; no searches | about 13 s (from the end of the run at 03:55:57 to the done file of the chain at 03:56:10) | one process |
| Phase 35, `phase35_enigh2_extcf.py --part check` | post hoc; the 24 runs of Phase 28: the standard deviation of each first-stage residual, whether `symiv.extcf.fit_extended` and the adapted function reproduce the first step of the run, and the degrees of freedom of each; no value of the test; no searches | not recorded (no log was kept; the records hold no time) | one process |
| Phase 35, `phase35_enigh2_extcf.py --part null --workers 2` | post hoc; 1,200 draws of the calibration where the control-function condition holds (25 for each of 8 shares, 3 schemes and 2 samples: 32,007 households in 9,003 sampling units and 16,087 in 4,501): the outcome generated from the first-step fit of the run, the first step cross-validated again and at the (J, q) of the run, the adapted LM2, the two Wald tests, x2 and the distances from the truth; no searches | about 25 min: the `secs` of the 1,200 draws sum to 3,010 worker-seconds (a mean of 3.3 s per draw on the whole sample, with a median of 3.2 and a range of 2.9 to 7.1, and of 1.7 on the half, with 1.7 and 1.5 to 4.6), halved for the two workers. No log was kept and the wall time was not recorded; the committed file is one pass of the 1,200 draws with the three schemes (§8) | 2 workers |
| Phase 35, `phase35_enigh2_extcf.py --part toy` | 320 samples of the toy design (n = 1,000 and 3,000, four standard deviations of the structural noise, seeds 0 to 39): the adapted LM2, `fit_extended` on the same first step, and the adapted LM2 with five things changed in turn; then `null.md` again; no searches | not recorded (no log was kept; the records hold no time) | one process |
| Phase 35, `phase35_enigh2_extcf.py --part records --adapted` | post hoc; the 24 runs of Phase 28: the first step refitted, the adapted LM2 and x2, the two Wald tests, R3, the functionals of x2 and its hold-out statistic, with the checks against the records of Phase 32; no searches and no candidate refitted | 52 s (the sum of the `secs` of the 24 records, 1.6 to 3.7 s each; on 19 December; no log was kept) | one process |
| Phase 35, `phase35_enigh2_extcf.py --part report`, `--part nullreport` | the 24 records and, for the reading rule, the draws of the calibration: `summary.md`; the draws and the toy samples: `null.md` | not recorded (seconds) | one process |
| Phase 36, `phase36_arms_table.py` | the 1,944 analysis records of Phase 26: the record's Table 2 and the pooled counts of the arms; nothing refitted | not recorded | one process |
| Phase 36, `phase36_strength.py --part run`, `--part enigh`, `--part report`; `phase36_strength_table.py` | descriptive; 4,032 used samples drawn again from their seeds and their first-stage statistics; the sample of Phase 28 and its two halves; the report; the record supplement's Table S101 | not recorded (no log was kept and the records hold no time) | one process |
| Phase 36, `phase36_listfirst.py --part load` | exploratory; the 4,032 candidate records read into `cache.pkl` (89 MB, not committed) | not recorded | one process |
| Phase 36, `phase36_listfirst.py --part pairs` | exploratory; 2,688 used samples of laws of the class drawn again, three formulas of each evaluated | 77 s (`phase36/listfirst/pairs.log`) | one process |
| Phase 36, `phase36_listfirst.py --part onereg` | exploratory; 3,084 used samples of Phases 17 (1,420), 18 (512) and 24 (1,152) drawn again, the first step fitted, the saved candidates evaluated; no searches and no candidate refitted | 1,402 s for 3,072 samples in the committed log (`phase36/listfirst/onereg.log`); the 12 others were done before it. The `secs` of the 3,084 records sum to 1,406 s | one process |
| Phase 36, `phase36_listfirst.py --part tables` | exploratory; 1,306 settings of 34 families of rules, the bootstrap over laws and samples, the report | 213 s (`phase36/listfirst/tables.log`) | one process |
| Phase 36, `phase36_inference.py --part verify --reps 200` | exploratory; 200 new samples of n = 1,000 for each of five pairs of a law and a form: the estimate and the standard errors | 127 s at its last line (`phase36/inference/verify.log`) | one process |
| Phase 36, `phase36_inference.py --part run --workers 2 --blocks 5` | exploratory; 168 used samples of Phases 26 and 27: the library on each half, the selection, the estimates on the other half with the standard errors, and the estimates on the full sample; no searches | 7,450 s of wall time in one pass, from 16:23:58 to 18:28:16 on 19 December. The seconds of the 168 records sum to 4.10 worker-hours, with a median of 74 a sample (44, 74 and 138 at d = 1, 2 and 3; `phase36/inference/results.md` §12) | 2 workers |
| Phase 36, `phase36_inference.py --part pseudo` | exploratory; the value to which each selected wrong form converges, 699 fits on noise-free samples of 60,000 draws | 172 s | one process |
| Phase 36, `phase36_inference.py --part boot` | exploratory; 60 resamples of the control-function spline on each of nine samples | 296 s (the sum of the `secs` of its nine records) | one process |
| Phase 36, `phase36_inference.py --part flags`, `--part report` | the flags of the true form checked again on the 168 records; `results.md` | not recorded | one process |
| Phase 36, `phase36_pcf.py --part run --workers 2 --max-priority 3` | exploratory; every recorded candidate of 3,024 used samples fitted with the control function | 5.8 worker-hours summed over the records; the last pass, 2,410 of the samples, 8,038 s of wall time | 2 workers |
| Phase 36, `phase36_pcf_lf.py --part run`, `phase36_pcf_lfg.py --part run` | exploratory; two tests of the selected and of the true form on the same samples | 1,876 and 1,764 worker-seconds summed over the records | 2 workers and 1 |
| Phase 36, `phase36_formula.py --part run --workers 1 --indices 4` | exploratory; the one procedure on 864 used samples with saved search fronts | 3,375 worker-seconds summed over the records | 1 worker |
| Phase 36, `phase36_pcf_boot.py --part run --workers 2 --indices 4` | exploratory; 199 resamples of 456 used samples | 4.2 worker-hours summed over the records | 2 workers |
| Phase 36, `phase36_enigh_formula.py --part run --workers 1` | post hoc; 24 units of the application with the saved fronts | 635 s summed over the records, at most 60 a unit | 1 worker |
| Phase 36, `phase36_enigh_boot.py --part run`, `phase36_enigh_size.py --part run` | post hoc; eight shares on all households each: 199 resamples of the sampling units with the selection repeated, and the change of the share with one more member | 1,404 and 1,337 s summed over the eight records of each (at most 289 and 277 a share) | one process |
| Phase 36, `phase36_enigh_distance.py`, then `--part boot` | post hoc; the formulas of the eight shares refitted on all households with the saved fronts and their distances from the spline, the formula of food away from home refitted from four starts on three samples and its profile in the second constant; then 100 resamples of the sampling units | not recorded (the records hold no time) | one process |
| Phase 36, `phase36_enigh_check.py` | post hoc; 24 units of the application: the first step refitted, the check at it and at six richer splines, Hansen's J of the sieve at two splines, the hold-out and the functionals of the sieve; no search | 147.5 s summed over the 24 records (median 3.3, at most 15.0 a unit) | one process |
| Phase 36, `phase36_enigh_weights.py --boot 99` | post hoc; eight shares on all households: the first step at the tuning of the record fitted without and with the expansion factors of the survey, and 99 resamples of the primary sampling units of the difference of the two fits; no search | 496.6 s summed over the eight records (at most 68.0 a share) | one process |
| Phase 37, `phase37_designs.py --part run --workers 1` (`--indices 4`, the default) | exploratory pilot of the designs `skew` and `hfs`: 144 samples of laws of Phase 26, the lists only, no search | 3,664 s (`phase37/logs/designs.log`; 3,660 summed over the records) | 1 worker |
| Phase 37, `phase37_laws.py --part draw --d 1`, `2`, `3`; `--part merge` | the 54 laws; no sample of the design is drawn | 879, 2,536 and 4,351 s (the `secs` of `laws_d1.json` to `laws_d3.json`), 2.2 hours in all | one process |
| Phase 37, `phase37.py --part run --workers 3 --trial` | the trial: 12 samples on seed index 1,990,537, with their searches | 1,321 s (`phase37/logs/trial.log`) | 3 workers |
| Phase 37, `phase37.py --part check` | 1,944 samples and fresh samples drawn and checked; no estimate | about 25 s (26 and 22 s, the two times it ran, from the start of the chain to the next line of its logs) | one process |
| Phase 37, `phase37.py --part run --workers 3` | 972 samples (971 with records): for each, three searches on the first step and P by the code of Phase 26, its analysis with the baselines, the candidate record of Phase 29, then F with its bootstrap (199 resamples), L, the true form and the adaptive sieve | 30.7 hours of wall time (05:19 on 20 December to 12:05 on 21 December, in two sessions of 2.2 and 28.5 hours around an interruption of about 3 minutes); 80.9 worker-hours summed over the `run_secs` of its run records (median 264 s a sample), 58.3 of them in its 2,913 searches, 1.8 over its analysis records, 2.2 over its candidate records and 6.9 over its formula records (median 20 s) | 3 workers |
| Phase 37, `phase37.py --part analysis` | the 971 samples: `expectations.md`, `summary.md` | about 40 s (the times of the two files and of `analysis.log`) | one process |
| Phase 37, `phase37_tables.py --laws`, `phase37_tables_971.py`, `phase37_figures.py`, `phase37_posthoc.py` | the tables and figures of the paper and its supplement from the records; no estimate | not recorded | one process |
| Phase 37, `phase37_snr.py` | post hoc: the results of the 971 samples by thirds of the signal-to-noise ratio of the law, and `paper/tables/supp_snr.tex`; no estimate | about 10 s (9.6 s in a run made to time it, whose files were identical to the committed ones) | one process |
| Phase 37, `phase37_checkn.py` | development, post hoc: 72 new samples of n = 32,000 (the 36 laws with one or two regressors in the designs `base` and `hfs`; 2 skipped because their outcome is not finite), the first step, the check and Hansen's J of the sieve at two splines; no search | 231.8 s summed over the 72 records ("4 minutes" in `checkn.md`) | one process |
| Phase 37, `phase37_cfdev.py --part run --workers 3`, then `--part report` | development and post hoc, on the 971 samples drawn again, with the saved fronts and the library forms of the run records: F refitted, the translog and Cobb–Douglas regressions with its control spline, F with the templates as its only candidates, the average of the candidates by BIC, a formula that ignores the endogeneity, LM2 and the extended first step, and a pairs bootstrap of the first step (199 resamples); no search | 4.1 hours of wall time for the 968 samples of its last pass (12:54:24 to 17:02:45 on 21 December, `phase37/cfdev/logs/run.log`; 3 samples were on record from an earlier start); 12.4 worker-hours summed over the `secs` of its 971 records (median 38 s a sample), 8.9 of them in the formula that ignores the endogeneity, 1.8 in the refit of F and 1.6 in the bootstrap; the report not timed | 3 workers |
| Phase 37, `phase37_splinej.py` | development and post hoc: the check of the control-function condition on the 971 samples; no search | 534 s summed over its 971 records (median 0.59 s a sample); 17:03:13 to 17:12:07 in its log | one process |
| Phase 37, `phase37_cfdev_tables.py` | `paper/tables/supp_cfdev_*.tex` from the development records (no longer printed in the supplement); no estimate | about 11 s (11.1 s in a run made to time it, whose tables were identical to the committed ones) | one process |
| Phase 37, `phase37_splineci.py --workers 3` | development and post hoc, on the 971 samples: the pairs bootstrap of the spline (199 resamples) one and two steps up the grid of its columns; no search | 61 minutes of wall time for the 969 samples of its last pass (18:13:24 to 19:14:24 on 21 December, `phase37/cfdev/logs/splineci.log`; 2 samples were on record from an earlier start); 3.0 worker-hours summed over the `secs` of its 971 records (10,955 s; median 10 s a sample) | 3 workers |
| Phase 37, `phase37_sens.py --part run --workers 3` | development and post hoc, on 324 of the 971 samples; reads the saved fronts; no search | 3.4 h of wall time for 323 samples (one was on record); 10.2 worker-hours in the records, median 96 s a sample | 3 workers |
| Phase 37, `phase37_seeds.py --part sim --workers 3`, `--part app` | development and post hoc: the three searches run twice more on the 54 samples of `base1000` with seed index 0 and on the eight shares of the application, and the procedure refitted | `--part sim`: 3.4 h of wall time for 107 runs (one was on record), 10.1 worker-hours in the records, median 328 s a run; `--part app`: 82 minutes for its 16 runs, median 293 s a run | 3 workers; one process for `--part app` |
| Phase 38, `phase38_laws.py --part draw --d 1`, `2`, `3`; `--part merge` | the 72 laws; no sample of the design is drawn | 1,422, 2,022 and 3,607 s (the `secs` of `phase38/laws_d1.json` to `laws_d3.json`; for one regressor, of the second run, the first having been stopped), 2.0 hours in all | one process for each number of regressors |
| Phase 38, `phase38.py --part run --workers 3 --trial` | the trial: 12 samples on seed index 1,990,538, with their searches | 2,914 s to the last of the 12 samples (`phase38/logs/trial_run.log`) | 3 workers |
| Phase 38, `phase38.py --part check`, `--part run --workers 3`, `--part analysis` | 792 samples: for each, the computations of Phase 37 and of its development, the check of the condition and, in two cells, the procedure on a split sample, with their searches; then the fourteen expectations | 171,800 s of wall time (47.7 h) for the first pass of the run, over the 792 samples (`phase38/logs/run.log`), of which about 44,400 s (12.3 h) with the laptop in hibernation or standby, so about 35.4 h running; summed over the records, 87.7 worker-hours in the run records (71.0 in the 2,376 searches), 2.1 in the analysis records, 1.7 in the candidate records, 4.7 in the formula records, 7.0 in the records of the further computations and 23.3 in those of the split (20.5 in its 864 searches), 126.5 in all, the low-power intervals included (see the text below); the 11 further passes over the failing sample about a minute each; the check about 20 s; the analysis not timed | 3 workers, on a laptop with four cores |
| Phase 38, `phase38_tables.py` | the tables of the paper and its supplement from the records; no estimate | not recorded | one process |
| Phase 39, `phase39.py --part count`, `--part run --workers 3`, `--part analysis` | 36 units on three samples of household budgets (21 on whole samples and groups, 15 splits), with their 153 searches | 66 min for the run (3.2 worker-hours in the records, 2.0 of them in the searches); under a minute for the analysis; the count not timed | 3 workers |
| Phase 39, `phase39_tables.py` | the tables of the paper and its supplement from the 36 records; no estimate | not timed | one process |
| Phase 40, `phase40_dev.py --design 37 --part run`, `--design 38 --part run`, `--design 37 --part pooled` | 971 and 792 samples drawn again and refitted with every variant and its intervals; 54 samples with pooled fronts | 18.1 worker-hours in the records | 2 workers |
| Phase 40, `phase40_size.py --part run` | 238 cells, 160,400 replications | 11.1 hours | one process |
| Phase 40, `phase40_tables.py`, `phase40_size_tables.py`, `phase40_region_tables.py`; `phase39_shape.py`; `phase37_figures_se.py` | tables and diagnostics from records | under a minute each | one process |
| Phase 40, `phase40_region_se.py` | standard errors clustered by law for the numbers of Section 8 of the paper, from the records of the development comparison; no estimate | about 3 minutes (2 min 55 s in one run, beside a job on three other cores; the file it wrote was identical to the committed one) | one process |
| Phase 41, `phase41.py --part app` | 15 units of the application with their searches | 38 minutes | 3 workers |
| Phase 41, `phase41.py --part run` | 24 cells, 9,600 replications, none failed; intervals on 2,880 of them and searches on 600 | 25.4 hours (the log of the job, `phase41/logs/`) | 3 workers |
| Phase 41, `phase41.py --part report`, `phase41_expect.py`, `phase41_tables.py` | the report, the expectations and the tables from the records | about a minute each | one process |
| Phase 41, `phase41_shape.py` | the 15 units of the application fitted again from the saved fronts, no search | under a minute (about 8 s a unit) | 3 workers |
| Phase 42, `phase42.py --part run` | 19 cells, 3,660 replications (2,140 with intervals, 320 with searches), 300 units on the constants and 60 with 399 resamples; none failed | 41.5 hours of wall time in two sessions (25.3 h for the first 1,617 units, 16.2 h for the other 2,403; the log of the job, `phase42/logs/run.log`). The wall time includes pauses of the machine (sleep), which the log does not separate; the records sum to 124.5 worker-hours (118.9, 3.8 and 1.8), which is 41.5 hours of three workers, so the pauses were short | 3 workers |
| Phase 42, `phase42.py --part app` | the three Engel samples and the food share of the survey on all 32,007 households, 999 resamples each | 3.2 hours (5, 5 and 7 minutes for the Engel samples, 189 for the survey) | 3 workers |
| Phase 42, `phase42_shares.py` | the seven other shares of the survey, 399 resamples each | 3.0 hours (53 to 80 minutes a share) | 3 workers |
| Phase 42, `phase42.py --part count`, `--part report`, `phase42_expect.py`, `phase42_tables.py` | the check of the seeds and of the estimator against `phase41.py`; the report, the expectations and the tables from the records | about a minute each | one process |
| Phase 44, `phase44.py --part run` | 52 cells, 17,411 units: 4,000 of the Monte Carlo with the searches and the intervals, 500 on samples of the survey, 400 on the control spline, 500 with 399 resamples, 12,000 on the size of the tests, 11 of the applications; none failed | 71.9 hours of wall time in one pass (the log of the job, `phase44/logs/run.log`); the records sum to 215 worker-hours: 168 for the Monte Carlo (medians of 153 s a unit at 2,000 households and 315 s at 8,000), 23 for the 399 resamples, 11 for the samples of the survey, 9 for the control spline, 5 for the size of the tests and 0.2 for the applications. The budget from trials was 294 worker-hours | 3 workers |
| Phase 44, `phase44.py --part count`, `--part report`, `phase44_expect.py`, `phase44_tables.py`, `phase44_main_tables.py` | the check of the seeds and of the estimator against `phase42.py`; the report, the expectations, the tables and the figures from the records; the compact tables cut from the tables | about a minute each (`phase44_tables.py` 71 seconds on records of the full size); seconds for the last | one process |
| Phase 45, `fetch_waves.py` | four waves of the survey (10 to 13 MB each, zipped) and the price indices of 55 cities | not timed (downloads) | one process |
| Phase 45, `phase45.py --part run` | 9 units: the five waves pooled without and with the searches, without the wave of 2020, the placebo, and each wave alone; 199 resamples for the first four; none failed | 3 hours 9 minutes of wall time (the job, `phase45/logs/chain_start.txt` and `chain_done.txt`: 20:14 to 23:23 on 1 January 2027), with the count, the report and the scoring. A trial of the placebo on the 32,007 households of the 2022 wave took 73 seconds for the estimates and 4.5 seconds a resample in one process | 3 workers |
| Phases 9 and 11 again with the corrected recovery check: `phase9.py --part analyze`, `phase11_arms.py --part compute` | the 180 runs of the two held-out laws whose count of constants changed, in each | about 4 h of wall time for the two steps together, from the log timestamps | 2 workers each, one after the other, while the Phase 12 searches ran |
| Every report script, `phase12_tables.py` | | seconds | |
| `pytest` / `pytest -m julia` / `smoke_pysr.py` | 253 / 3 / 1 | about a minute for the 130 tests that predate Phase 24 (49 s and 64 s in two runs); 10.6 min for 187 of them in one run while another job used every core, so an upper bound; 6.4 min (387 s) for the 213 of that date in one run on 19 December (`213 passed, 10 deselected`; what else the machine ran was not recorded); 12.0 min (717 s) for the 250 of that date in one run on 21 December (`250 passed, 10 deselected`) while other programs ran on the machine, so an upper bound; the three of `test_cfcheck.py` were added after that run and were not timed with the rest / about 1 min for the two tests of `test_search.py`, the third (`test_procedure.py`) not timed / about 6 min (two searches of about 2.5 min each plus Julia's start-up) | |

In total about 62 hours of compute for Phases 2 to 10, the sum of their rows above; about 49 hours of wall time with two shards for Phases 3 and 4
and the Phase 9 searches and analysis side by side. The searches take about 41 hours of it, the analyses about 17, and the
Phase 10 steps, which do both in one pass, about 3.5. The check of §5.5, which recomputes from the saved fronts,
needs about 8.5 hours for Phases 4 to 7 about 11 hours with the two Phase 8 analyses and about 13 with the ENIGH reanalysis of Phase 10, almost all in the Phase 4,
Phase 7 and Phase 8 analyses. The analyses with the pilot robust weight take longer than the two-step analyses did
(the Phase 4 analysis 3 h 22 min against 2 h 20 min, the Phase 7 analysis 3 h 8 min against 1 h 26 min, the
diagnostic 41 min against 15): with a given weight `fit_gmm` starts the second step from two points for every
candidate, and the pilot fit is computed once per sample.

Phase 11 adds about 95 hours as measured, the sum of its rows (about 157 hours with Phases 2 to 10). Its jobs ran side
by side, seven processes at a time on four cores, while the machine was also running unrelated work, so these times
are upper bounds: the same replication of part A took 52 to 92 s depending on the load. Most of it is the calibrated
simulation (54 hours), whose part A fits and tests three forms on 32,000 clustered observations 1,500 times and whose
part B runs the application 60 times.

Phase 12 adds about 28 hours as measured, the sum of its rows: 4.7 of search, 13.9 for the six candidate sets on
the 748 saved searches, 1.3 for the ENIGH variants, 8.3 for the applications selected again and 0.2 for the
Angrist–Krueger run, with minutes for the rest (about 185 hours with Phases 2 to 11; the recomputation of the 180
runs of Phases 9 and 11, about 4 hours of wall time, is not in these sums). Its jobs also ran side by side on a
machine in use, so the sums over runs are upper bounds on what one job at a
time would need; in wall time the whole of Phase 12 took about eight hours. Table S100 of the record supplement (`tab:compute`)
and the figure of about 185 hours in the record's replication statement include it.

Phase 13 adds about 11 hours: seconds for the count and for the recount at other weights, about three minutes for
the three bands, 0.85 hours for the reports with the untrimmed distance, minutes for the fits of the selected form
and for the score of the search's own pick, 1.8 hours for the reports of the pool, 1.0 hour for the band from the
formula confidence set, 3.2 hours for the repeated searches, 1.6 hours for the verdict over the whole accepted set,
minutes for the conditions of the theory and for the guards one at a time, 1.0 hour for the report without the
guards and about 1.2 hours for the four searches pooled. The steps without a search sum to about 8
hours. These figures are the durations of the jobs as launched, with the numbers of workers shown, and not sums
over run records (except where the table says so); the reports of the pool, the formula band, the whole accepted
set, the unguarded report and the pooled searches shared the machine with other jobs, so their times are upper
bounds. Table S100 and the figure of about 185 hours do not include Phase 13.

Phase 14 adds about 6.7 hours: 27 minutes for the draw of the laws, and the rest for the 708 searches with
their scoring and for the analysis.

Phase 15 adds about 3.6 hours: 3 h 34 min for the 512 searches with their scoring, as measured with 3 workers on a
machine in use, so an upper bound, and under two minutes for the rest (14 seconds for the analysis, 57 for the
exploration on the runs of Phases 12 and 14, 28 for the check on ENIGH, seconds for the laws, the report and the
tables). Its steps without a search sum to those two minutes; the scoring of the saved fronts without the searches
was not timed apart (§5.5).

Phase 16 adds about 4.3 hours: 4 h 18 min for the 384 searches with their scoring, as measured with 3 workers on a
machine in use by another job, so an upper bound, 47 seconds for the analysis and seconds for the report and the
table. Three of its four cells have n = 8,000, which is why its 384 runs took longer than the 512 of Phase 15. The
scoring of the saved fronts without the searches was not timed apart (§5.5). Table S100 of the record supplement and the
figure of about 185 hours do not include Phases 13 to 17; the paragraph after that table in the record supplement gives
their times. The last fourteen rows of Table S100 are the two steps of Phase 21, the stable check of Phase 22, three
steps of Phase 19 (the size and power study, the whole accepted sets and the audit), Phase 18, Phase 24, Phase 28,
Phases 26 and 27, Phase 30, Phase 31 and Phase 34 (§6.1); they are not in the sum of about 185 hours either, and
Phases 20, 29, 32, 33, 35, 36 and 37 have no row in that table.

Phase 25 is development work on trial seeds and is not part of the rerun; its trial logs, committed in
`phase25/trial/`, give its times.

Phase 17 adds about 34 hours, the sum of its rows: 15.0 for the 1,420 runs with their 1,740 searches and their
scoring, 8.4 for the analysis, 8.4 for the size study, 1.5 for the sensitivity study and about 40 minutes for the
ENIGH functionals (4 of search, 33 of analysis and bootstrap), with seconds for the laws, the reports and the
tables. Its jobs ran side by side on the four cores of a machine in use: the searches with 3 workers, the size
study with 1 and the ENIGH study with one process started within eight minutes of one another on 8 December, so the
three times are upper bounds on what each needs alone; the analysis and the sensitivity study ran one after the
other, after the searches, in the same chain of commands. In wall time the whole of Phase 17 took 24 h 53 min, from
16:01 on 8 December to 16:54 on 9 December. The analysis is slow for a step without a search because kernel IV is
computed for every run and takes minutes at n = 8,000: the 180 runs of `strong8` have a median of 6.6 minutes each.
The steps without a search sum to about 19 hours; the scoring of the saved fronts without the searches was not
timed apart (§5.5), and its `secs` fields sum to 23.9 hours over the runs, about 8 hours with 3 workers if it
scales as the run step did.

Phase 18 adds about 29 hours of wall time with 3 workers: 28.0 for the 512 samples with their 2,560 searches and the
scoring of 5,056 candidate sets, and 68 minutes for the analysis, with 74 seconds for the stable check; the draw of
the laws, 73 minutes by the script's docstring, was not logged, and the times of the report, of the scoring of the
expectations and of the table by seed were not recorded. Summed over the records it is 87 hours: 50.3 of search, 33.6
of scoring and 3.3 of analysis. The run step shared the four cores with the audit and the whole-set step of Phase 19
and with the steps of Phase 20, so its wall time is an upper bound. The scoring of the saved fronts without the
searches was not timed apart (§5.5).

Phase 19 adds about 32 worker-hours: 2.0 for the report under the three statistics on the 216 runs, 10.56 for the
size and power study, 3.56 for the whole accepted set and 15.89 for the optimization audit. In wall time the four
steps took 1 h 1 min, 5 h 17 min, 3 h 34 min and 7 h 58 min; the last two ran side by side and next to the searches
of Phase 18. The number of workers of each step is not in its log. No step of Phase 19 runs a search.

Phase 20 adds about 12 hours, the sum of the seconds stored in its records (42,097 s, which include 15 minutes for
its six searches and the trial units that are in `weighted.jsonl` and `uncertainty.jsonl`): about half of it is the
uncertainty of the functionals (5.9 h), then the exclusion runs (2 h), the orange-juice covariances (1.5 h), the
five-search analysis (1 h), the weighted analysis and its bootstraps (0.6 h) and the rank safeguard (0.4 h). The
numbers of workers and the wall times are not in the records, and the time of the figure was not recorded.

Phase 21 adds 5 h 43 min of wall time (335 s for the metrics and 5 h 37 min for the report of the templates alone on
the 3,552 runs), or 11.5 hours summed over the runs; the number of workers is not in the log. Phase 22 adds 22
minutes summed over its 9,911 computations and 15 minutes for the 1,420 rows of `defect_a_cf_deviation.py`; the
times of `defect_b_ar_pinv.py` were not recorded.

Phase 24 adds about 37 hours of wall time with 2 workers: 36.6 for the 1,152 samples with their 3,456 searches and
the scoring of 5,040 candidate sets, and 34 minutes for the analysis, with under a minute for the report and the
scoring of the expectations; the time of the check of the draws was not recorded. Summed over the records it is 74.4
hours: 44.3 of search, 28.9 of scoring and 1.1 of analysis. The run step was interrupted twice and resumed from its
records each time (the records hold each search and each sample once), and it shared the machine with other jobs,
so its wall time is an upper bound. The scoring of the saved fronts without the searches was not timed apart
(§5.5).

Phase 26 adds 70.5 minutes for the draw of the laws (made once, before its specification was committed) and about
30 seconds for the check of the draws. Its run, with 7,776 searches, took 74.4 hours of wall time in two
sessions (`phase26/logs/run.log`): 22.2 hours with three workers from 01:05:32 on 12 December, in which 376 samples
were done, and, after its job was restarted, 52.2 hours with four workers from 23:21:03 on 12 December to 03:30:50
on 15 December for the other 1,568. Each session is measured from its first log line to its last sample (80,025 s
and 187,787 s); under two minutes passed between them. The machine ran other jobs beside it, among them Phase 28
with one worker from 11:36 on 13 December to 01:58 on 14 December, so the wall time is an upper bound. The seconds
in the run records sum to 274.9 worker-hours: 179.4 of search and 95.4 for the first step, the library, the refits,
the selections and the reports. The analysis took 40.5 minutes with four workers (2.7 worker-hours summed over its
records), and the report, the figures and the scoring of the expectations about 12 seconds together. No run record
has an error and no analysis record an exception (`phase26/summary.md`, section 13). Each search front is saved as it ends (`phase26/search_cache/`), so the scoring can
be recomputed without the searches (§5.5).

Phase 27 adds 11.2 hours of wall time with four workers for its run with 1,296 searches (04:15:53 to 15:26:56 on
15 December; its job started when that of Phase 26 had ended, and the second pass of the run found every sample
done) and 8 minutes for its analysis. The seconds in its run records sum to 44.6 worker-hours, 30.6 of search and
14.1 for the rest, and those of its analysis records to 0.5. No run record has an error and no analysis record an
exception (`phase27/summary.md`, section 12). Its fronts are saved in
`phase27/search_cache/`.

Phase 28 adds about 14.5 hours of wall time with 1 worker, from the start of its job at 11:36 on 13 December to its
end at 02:08 on 14 December: 14.4 hours for the 24 run units with their 72 searches, 9 minutes for the analysis and
seconds for the count and the report; the times of the tables and of the figure, written afterwards, were not
recorded. Summed over the records the run is 14.4 hours, of which 2.1 are the searches and 8.9 the identification
reports of the eight whole-sample units. It ran next to the run of Phase 26 on 4 workers, so its wall time is an
upper bound. Its fronts are saved in `phase28/search_cache/` (committed), and the recomputation without the
searches should take about 12.3 hours with 1 worker, the run less its searches (not measured; §5.5).

Phase 29 adds 1.7 hours with three workers for its candidate records (6,011 seconds for 2,364 of the 2,376 samples,
17:13:57 to 18:54:08 on 15 December; no search) and 5 minutes for the recomputation of 12 samples from their fronts.

Phase 30 adds 21.8 hours of wall time with three workers for its run with 2,376 searches, in one pass from 22:29:30
on 15 December to 20:15:02 on 16 December (`phase30/logs/run.log`); the run of a sample is followed, in the same
worker, by its analysis and its candidate record, so the three are in that time. The seconds in its run records sum
to 62.7 worker-hours, 38.8 of search and 23.9 for the first step, the library, the refits, the selections and the
reports; those of its analysis records to 1.2 and of its candidate records to 1.4. The check of the draws took about
25 seconds and the analysis with the scoring of the expectations about 5. No run record has an error, no analysis
record an exception and no candidate record an error (`phase30/summary.md`, "Records"). Whether the machine ran
other jobs beside it was not recorded. Its fronts are saved in `phase30/search_cache/`.

Phase 31 adds 8.7 hours of wall time with three workers for its run with 648 searches, in one pass from 13:59:59
to 22:44:37 on 17 December (`phase31/logs/run.log`, 31,478 seconds to the last sample); as in Phase 30 the run of a
sample is followed, in the same worker, by its analysis and its candidate record. The seconds in its run records
sum to 25.4 worker-hours, 17.1 of search and 8.3 for the first step, the library, the refits, the selections and
the reports; those of its analysis records to 0.3 and of its candidate records to 0.4. The check of the draws took
about 25 seconds and the analysis with the scoring of the expectations about 7. No run record has an error, no
analysis record an exception and no candidate record an error (`phase31/summary.md`, "Records"). Whether the
machine ran other jobs beside it was not recorded; its trial of 6 samples (1,407 seconds with three workers) ran
while the machine was shared with another computation, as the message of commit `7da503e` says. Its fronts are
saved in `phase31/search_cache/`.

Phase 32 adds 95 seconds for its 24 records (the sum of their `secs`; one process, no search); its report was not
timed.

Phase 33 runs no search. The docstring of its script gives about 50 minutes with two workers, on a machine that ran
other jobs, for the diagnostics of the 3,384 samples (`--part diag`; the `secs` of its records sum to 4,895) and
about 12 minutes for the second pass (`--part lm2`). The 756 exploratory draws (`--part nonpar`) and the tables
(`--part rules`) were not timed, and no log of the phase was kept.

Phase 34 adds 25.2 hours of wall time with three workers, from the start of its job at 02:44:38 on 18 December to
its done file at 03:56:10 on 19 December (`phase34/logs/`): about 57 seconds for the check of the draws, 488 seconds
for the 3,240 first-step samples of Part N (`runN.log`; no search; 0.4 worker-hours summed over the records), 25.0
hours for the run of Part F with 1,944 searches, in one pass from 02:53:52 on 18 December to 03:55:57 on 19 December
(`run.log`, 90,125 seconds to the last sample), and about 13 seconds for the analysis with the scoring of the
expectations. As in Phases 30 and 31 the run of a sample of Part F is followed, in the same worker, by its analysis
and its candidate record, and here also by the extension of that record (LM2, the extended control function and
the distance of every candidate from it). The seconds in the run records sum to 72.5 worker-hours, 49.3 of search
and 23.2 for the first step, the library, the refits, the selections and the reports; those of the analysis records
to 1.0, of the candidate records to 1.3 and of their extension to 0.2. No record of Part N has an error and each
reproduces the first step; no run record has an error, no analysis record an exception and no candidate record an
error (`phase34/summary.md`, "Records"). Whether the machine ran other jobs beside it was not recorded. Its trial of
15 first-step and 6 full samples (1,118 seconds for the full samples with three workers,
`phase34/trial/logs/run.log`) ran before the specification was committed. Its fronts are saved in
`phase34/search_cache/`.

Phase 35 runs no search. Its calibration (`--part null`) adds about 25 minutes with two workers: the `secs` of its
1,200 draws sum to 3,010 worker-seconds, a mean of 3.3 seconds a draw on the whole sample and of 1.7 on a half,
each draw fitting the first step twice (cross-validated again, and at the basis of the run). Its 24 records of the
application add 52 seconds (the sum of their `secs`; one process). The check of the structure (`--part check`), the
320 samples of the toy design (`--part toy`) and the two reports were not timed, and no log of the phase was kept:
the wall time of the calibration is its worker-seconds halved, not a measurement.

Phase 36 runs no search. The run of its intervals took 7,450 seconds with two workers (4.10 worker-hours summed over
its 168 records) and its one-regressor recomputation 1,402 with one process; its other timed steps took 77, 127, 172,
213 and 296 seconds. The wall time of the run is that of its log (`phase36/inference/logs/`, which git ignores, as it
does the log of `--part pseudo`); those of `pairs`, `onereg`, `tables` and `verify` are in committed logs. The parts of
`phase36_strength.py`, `--part load`, `--part flags`, `--part report` and the two table scripts were not timed in a
record. Of the programs on the application, `phase36_enigh_formula.py` took 635 seconds and `phase36_enigh_check.py`
147.5, the sums of the `secs` of their 24 records, and `phase36_enigh_boot.py` and `phase36_enigh_size.py` 1,404 and
1,337, the sums over their eight; `phase36_enigh_distance.py` (both parts) and `phase36_enigh_table.py` were not timed
in a record. `phase36_enigh_weights.py --boot 99` took 496.6 seconds, the sum of the `secs` of its eight records (at
most 68.0 a share).

Phase 37 ran as the job `jobs/phase37.job.json` with three workers. The run began at 05:19:45 on 20 December, after
the check; 85 samples were written by 07:34 (8,064 seconds into the run), when the job was stopped from outside; it
was restarted at 07:37:25, ran the check again and resumed at 07:37:52 from the records, and its pass over the 887
samples still to do ended at 12:05:47 on 21 December (102,475 seconds), 886 written and one failed. The wall time of
the run, about 30.7 hours, is the sum of the two sessions (2.24 and 28.47 hours). The chain then repeated the run 11
times over the failed sample, about 13 seconds each, gave up at 12:08:12 (`phase37/logs/chain_failed.txt`) and ran
the analysis, whose files are dated 12:08:22 to 12:08:51. The worker-hours are sums over the records: `run_secs` of
the 971 run records (80.9 hours; the `secs` of their 2,913 searches, 58.3), `analysis_secs` (1.8), the `secs` of the
candidate records (2.2) and of the formula records (6.9). The logs are in `phase37/logs/`, which git ignores. The check
at n = 32,000 (`phase37_checkn.py`, one process) took 231.8 seconds, the sum of the `secs` of its 72 records. `phase37_snr.py` took 9.6 seconds and `phase37_cfdev_tables.py` 11.1 in runs made to time them, which wrote
files identical to the committed ones; the other programs that write tables and figures were not timed. The
development on the samples ran as the jobs `jobs/phase37_cfdev.job.json` (`--part run --workers 3`; the report,
`--part report`, was run apart and not timed) and `jobs/phase37_splinej.job.json`, which waits for the first: the last
pass of the run began at 12:54:24 on 21 December with 968 samples to do (3 were on record from an earlier start) and
ended at 17:02:45 (14,901 seconds; 968 written, none failed), and the check on each sample ran from 17:03:13 to
17:12:07. The worker-hours are sums over the records: the `secs` of `records.jsonl` (12.4 hours; 8.9 of them in the
formula that ignores the endogeneity, 1.8 in the refit of F and 1.6 in the bootstrap of the spline) and of
`splinej.jsonl` (534 seconds). The intervals with less smoothed splines ran as the job
`jobs/phase37_splineci.job.json` with three workers: its last pass began at 18:13:24 on 21 December with 969 samples
to do (2 were on record from an earlier start) and ended at 19:14:24 (969 written, none failed), and the `secs` of
`splineci.jsonl` sum to 10,955 seconds (3.0 worker-hours; median 10 seconds a sample). The sensitivity study
(`phase37_sens.py`) and the searches run again (`phase37_seeds.py`) were run by the jobs of §1, after the evaluation.
The pass of the sensitivity study began at 20:01:27 on 23 December with 323 samples to do (1 was on record) and its
job ended at 23:26:40; the `secs` of `sens/records.jsonl` sum to 10.2 worker-hours (median 96 seconds a sample).
The simulated part of the searches run again began at 23:26:54 with 107 runs to do (1 was on record) and wrote its
last record at 02:48:30 on 24 December; the `secs` of `seeds/sim.jsonl` sum to 10.1 worker-hours (median 328 seconds a
run). After that record two of its three worker processes did not exit and the pass waited for them; they were
stopped by hand at 12:38, the chain went on, and no record was lost. The part of the application then ran its 16
runs, one at a time, from 12:38:44 to 14:00:49 (the `secs` of `seeds/app.jsonl` sum to 1.4 hours). The logs of the
development are in `phase37/cfdev/logs/`, which git ignores; those of these two studies, `phase37/sens/logs/` and
`phase37/seeds/logs/`, are committed.

Phase 38 ran as the job `jobs/phase38.job.json` (now `jobs/phase38.job.json.ended`) with three workers on a laptop
with four cores. The first pass of its run, over the 792 samples, went from 20:06:09 on 21 December to 19:49:29 on 23
December 2026: 171,800 seconds, 47.7 hours of wall time (the first line and the first line `pass done` of
`phase38/logs/run.log`, whose lines carry the seconds elapsed). The laptop was in a low-power state for about 12.3
of those hours. The log has three intervals of 34,880, 3,187 and 7,364 seconds between two consecutive lines, where
the median interval is 146 seconds and the next longest 588. The system event log of the machine, which is not in
the repository, has a hibernation from 23:17:20 on 21 December to 08:51:34 on 22 December (34,454 seconds) and two
periods of standby on 23 December, from 07:48:03 to 08:36:33 and from 12:26:36 to 14:23:52 (2,910 and 7,036 seconds).
Without those 44,400 seconds the pass took about 35.4 hours, 2.7 minutes of wall time a sample. Summed over the
records, the seconds are 87.7 worker-hours in the run records (`run_secs`; 71.0 of them in the 2,376 searches), 2.1
in the analysis records (`analysis_secs`), 1.7 in the candidate records, 4.7 in the formula records, 7.0 in the 791
records of the further computations (`secs.total` in `extras.jsonl`) and 23.3 in the 288 records of the split (20.5
of them in its 864 searches): 126.5 in all. These sums include the low-power intervals for the samples that were in
progress then: eight records (six run records, one analysis record and one split record) have more than 2,900
seconds each and 28.3 hours together, and the other records sum to 98.2 worker-hours. The median run record has 303
seconds. The eleven further passes, over the one sample that fails (§5.4, step 32), took about a minute each and
ended at 20:01:10. The check of the draws took about 20 seconds (from the line of `phase38/logs/chain_start.txt` to
the first line of `run.log`); the analysis and `phase38_tables.py` were not timed. The trial of its code (12
samples, three workers) took 2,914 seconds to its last sample (`phase38/logs/trial_run.log`), and the draw of its
laws 1,422, 2,022 and 3,607 seconds (the `secs` of the three files). The run step of Phase 39 took 66 minutes with three workers on the same laptop (14:01:35 to 15:07:09 on 24 December,
`phase39/logs/run.log`; the last of the 21 units on whole samples and groups was written at 14:28 and the 15 splits
ended at 15:07); its records sum to 3.2 worker-hours, 1.3 in `runs.jsonl` and 1.9 in `splits.jsonl`, and the 153
searches to 2.0 (the `secs` of the files of `phase39/search_cache/`). The analysis took under a minute. The logs of Phase 38 are in `phase38/logs/` and are
committed, 15 of the 16 files with the records of the run (commit `992a363`) and
`phase38/logs/laws_d1_first.log`, the log of the first run of the generator of the laws for one regressor, before
them, although git ignores folders of that name; those of Phase 39 are in `phase39/logs/` (5 files) and are committed in the same way, with the records of the run (commit `29db2cf`).

### 3.4 Randomness: what reproduces exactly

**Samples.** Every simulated sample is drawn by `np.random.default_rng(seed)` (PCG64) inside `symiv.dgp`, with the
seeds listed below, so the data of every run are reproducible from the run's key. NumPy does not promise identical
`Generator` streams across releases (NEP 19); with the pinned NumPy 2.5.3 the samples are exact, with another
release they are expected to agree but that is not guaranteed.

| Where | Seeds |
|---|---|
| Phase 2 | 0–49 (main), 0–19 (sensitivity) |
| Phase 3 | 0–49 per cell |
| Phase 4 | 0–11 in every grid; 12–49 added to the 15 headline cells by `--grid headline` |
| Phase 5 inference | the Phase 4 sample A is the run's seed; the R fresh samples B use `100_000 + 100·seed + k` |
| Phase 5 split | fresh samples as in `phase5_split.py` (R = 5 per run) |
| Phase 4 separation and Phase 5 discrete | 20,000 noise-free draws with seed 10,000 and seed 0 |
| Identification diagnostic | the random starts of its refits use the run's seed (Phase 5), 0 (Engel) |
| Phase 6 simulated | 0–19 per law |
| Phase 6 Engel, Phase 7 | PySR `random_state` 0 (Engel) and `1000·seed + k` for restart k (Phase 7) |
| Phase 8 rescoring | the samples of the Phase 4 runs it rescores; no new draws |
| Phase 8 heteroskedastic design | 0–29 per cell (360 runs); the seed is the outer loop, so an interrupted search leaves every cell with the same number of seeds |
| Phase 9 | 12–29 added to the fifteen breadth cells that had 12 seeds; 0–29 in the instrument-strength and held-out cells |
| Phase 12, the confirmatory runs | 100–119 for the laws of the main grid and the held-out laws, 100–111 for the random laws; no earlier experiment used a seed above 49 |
| Phase 12, the random laws | generator seed 20261206 (`LAW_SEED` in `phase12.py`), and 20261207 for the reference sample that screens them, which is used in no run |
| Phase 12, inference | sample A is the run's seed; the independent sample B uses seed + 100,000 |
| Phase 12, oracle coverage | 5000–5149 in each of the six cells |
| Phase 12, Angrist–Krueger | the 30,000-observation search subsample and the 50,000-observation report subsample are drawn with seeds 0 and 1, as in `phase6_ak.py` |
| Phase 13, band | the data of each run from its Phase 12 seed; the Gaussian draws of the critical value from `numpy.random.default_rng([20261213, crc32('grid|design|law'), seed])` (`BAND_SEED` in `phase13_band.py`), so they depend only on the run's identity |
| Phase 13, untrimmed distance | the data of each run from its Phase 12 seed; no other draws |
| Phase 13, fits of the selected form; report of the pool | the data of each run from its Phase 12 seed; the random starts of the refits and of the S statistic use the run's seed, as in Phase 12; no other draws |
| Phase 13, the search's own pick | the data of each run from its Phase 12 seed; no other draws |
| Phase 13, band from the formula confidence set | the data of each run from its Phase 12 seed; the proposals for the constants from `numpy.random.default_rng([20261207, crc32('grid|design|law'), seed])` (in `phase13_formulaband.py`), so they depend only on the run's identity |
| Phase 13, other weights of the structure term | none: a recount from stored scores |
| Phase 13, repeated searches | the data of each run from its Phase 12 seed (100–103 in the cells of the main grid and of the held-out laws, 100–102 in those of the random laws); the three searches of a run pass no `random_state` and differ for that reason; the refits use the run's seed, as in Phase 12 |
| Phase 13, the whole accepted set | the data of each run from its Phase 12 seed; the proposals for the constants from `numpy.random.default_rng([20261209, crc32('grid|design|law'), seed])` (in `phase13_fullset.py`), so they depend only on the run's identity; the grid benchmark has no draws |
| Phase 13, conditions of the theory; the unguarded report; the guards one at a time | the data of each run from its Phase 12 seed; the fits and the reports use the run's seed, as in Phase 12; no other draws |
| Phase 13, the four searches pooled | the data of each run from its Phase 12 seed; the fronts are read from `phase12/runs.jsonl` and `phase13/reruns.jsonl`; the refits use the run's seed, as in Phase 12 |
| Phase 14, the runs | 200–209 for the laws outside the class at n = 2,000 in each of the four settings, 200–207 at n = 8,000, 200–205 for the new random laws; no earlier experiment used a seed above 119. The trial runs (`--trial`) use 900 and above |
| Phase 14, the laws | generator seed 20261207 for the six smooth laws (`OUT_LAW_SEED` in `phase14.py`), 20261208 for the thirty random laws (`NEW_LAW_SEED`), and 20261209 for the reference sample that screens them, which is used in no run |
| Phase 14, the analysis | the fresh sample of a run uses seed + 100,000; the folds of the penalized sieve use seed 0; the bands use the draws of `phase13_band.py` and `phase13_formulaband.py`, seeded by the run's identity |
| Phase 15, the runs | 300–307 for each of the sixteen laws in each of the four settings, all at n = 2,000; no earlier experiment used a seed between 210 and 899. The trial runs (`--trial`) use 900 and above (every 43rd run of the design, with 600 added to its seed) |
| Phase 15, the laws | generator seed 20261215 for the eight drawn laws outside the class (`LAW_SEED` in `phase15.py`); the four fixed laws outside the class and the four textbook laws have no draw |
| Phase 15, the analysis | the data of each run from its seed; the check has no draws |
| Phase 15, the exploration | the data of each run of Phases 12 and 14 from its seed and parameters; no other draws |
| Phase 15, the check on ENIGH | none: the survey sample and the saved selections |
| Phase 16, the runs | 400–405 for each of the sixteen laws of Phase 15 in each of the four cells (n = 8,000 in three cells, n = 2,000 in one); no earlier experiment used a seed between 308 and 899. The trial runs (`--trial`) use 900 and above (every 47th run of the design, with 500 added to its seed) |
| Phase 16, the laws | no draw: the laws are read from `phase15/laws.json` |
| Phase 16, the analysis | the data of each run from its seed; the check has no draws |
| Phase 17, the runs | 500–504 for each of the thirty-six laws in each of the seven cells (n = 2,000 in six cells, n = 8,000 in one); the second searches of the cell `strong` (`grid = rep`) use the same seeds and so the same samples; no earlier experiment used a seed between 406 and 899. The trial runs (`--trial`) use 900 and above (every 97th run of the design, with 400 added to its seed) |
| Phase 17, the laws | generator seed 20261220 for the thirty-two drawn laws outside the class (`LAW_SEED` in `phase17.py`); no screening and no reference sample; the four textbook laws have no draw |
| Phase 17, the analysis | the data of each run from its seed; the fresh sample uses seed + 100,000 (`phase14.FRESH_OFFSET`); kernel IV uses the run's seed for its sample split; the folds of the penalized sieve use seed 0; the proposals of the whole-set verdict come from the generator of `phase13_fullset.py`, seeded by the run's identity; the check and the control-function spline have no draws |
| Phase 17, the size study | 700000 + rep for rep = 0, …, 499, the same 500 seeds for each of the 4 laws in each of the 8 designs (`SEED0` in `phase17_size.py`); the GMM fit and the starts of the S statistic use the sample's seed |
| Phase 17, the sensitivity study | no new draws: the data of each run from its Phase 17 seed, and the starts of the refits and of the report from the same seed |
| Phase 17, the ENIGH functionals | PySR `random_state` 0 for the three searches (the settings of `phase6_engel.searches`); seed 0 for the selection, the report and the sieve curve; the cluster bootstrap uses `numpy.random.default_rng(20261208 + offset)` (`BOOT_SEED` in `phase17_enigh.py`), the offset being 10 × the index of the sample (all households, then the three compositions) plus 1 for the weighted run: 20261208 and 20261209 for all households, then 20261218, 20261219, 20261228, 20261229, 20261238 and 20261239, as stored in the field `bootstrap.*.seed` of `enigh_use.json` |
| Phase 18, the runs | 600–603 for each of the thirty-two laws in each of the four cells (n = 2,000 in three cells, n = 8,000 in one); no earlier experiment used a seed between 600 and 699. Every search of a sample (`s1`, `s2`, `s3`, `m`, `e`, `f`, `u100`, `unorm`) and every candidate set use the same sample. The trial runs (`--trial`) use seed 900, and the trial of the baselines (`phase18_baselines_trial.py`) 910 and above |
| Phase 18, the laws | generator seed 20261222 for the twenty drawn laws outside the class and 20261223 for the eight random laws inside it (in `phase18.py`); the four textbook laws have no draw |
| Phase 18, the analysis | the data of each run from its seed; the fresh sample uses seed + 100,000; the baselines, the folds of the penalized sieve and the whole-set verdict as in Phase 17; the tuned kernel IV and the RKHS estimator of `symiv.baselines.mliv` take the run's seed; the intervals of `summary.md` are a bootstrap over laws of 2,000 resamples with seed 20261225 |
| Phase 18, the stable check, the expectations, the table by seed | the data of each run from its seed; no other draws |
| Phase 19, the audit, the three statistics on the runs, the whole accepted set | no new samples: the data of each of the 216 runs from its Phase 17 seed (500 or 501). The larger search of the audit (Latin hypercube starts and differential evolution, in `phase19_common.py`) uses 1000 × the run's seed + the index of the candidate; the starts of the whole-set step use 1000 × the run's seed + the index of the form; the simulated quantile that replaces Imhof's method where it fails uses `default_rng([20261219, K])` |
| Phase 19, the size and power study | 1,900,000 + rep for each design, law and sample size (`SEED0` in `phase19_stat.py`); the chi-square draws of the design `t3` use `default_rng([seed, 1903])`; the reference sample uses seed 1,899,999; the trial runs 1,990,000 and above |
| Phase 20, the searches on ENIGH | PySR `random_state` 0 for the weighted search; the five searches of `phase20_stability.py` pass no `random_state` |
| Phase 20, the bootstraps and the ranges | weighted: `default_rng(20261209 + 10 × the index of the cell + 0 for the bootstrap of primary sampling units, 1 for the stratified one)`; uncertainty: `default_rng(20261208 + 10 × the index of the sample + the index of the weighting)`, the seeds of `phase17_enigh.py`, also for the starts of the ranges over the accepted constants; orange juice: the moving-block bootstrap of 999 draws uses 20261209 + 100 × the index of the product + the block length (`MBB_SEED` in `phase20_oj.py`), and its audit seed 1 for the additional starts; the fits use seed 0, as in the applications |
| Phase 20, exclusion, rank, domain, figure | no draws other than the seeded starts of the fits (seed 0; the run's seed for the saved runs of design D4; seed 1 for the report subsample of Angrist–Krueger, as in `phase12_ak.py`) |
| Phase 21 | no new samples: the data of each of the 3,552 runs from its seed and parameters, the fresh samples of Phases 14 and 17 from seed + 100,000; the intervals by law are 2,000 resamples of the laws with `default_rng(20261221)` |
| Phase 22 | no new samples and no draws: the data of each simulated record from its seed, the survey sample for the application groups |
| Phase 24, the runs | seed indices 700–711 for each of the thirty-two laws of Phase 18 in each of the three cells (all at n = 2,000); no earlier experiment used a seed index between 700 and 711. The seed of a sample is `symiv.derived_seeds.derived_seed("phase24/sample", i, law, cell)` for seed index i: the SHA-256 digest of the labels is the entropy of a `numpy.random.SeedSequence`, reduced to an integer between 10,000,000 and 2^31 − 1. It is the field `seed` of the records, with the index in `seed_index`, and it also seeds the starts of the refits and the split of the tuned baselines, as the seed did in Phase 18. The fresh sample has the seed derived from `("phase24/fresh", i, law, cell)` (`fresh_seed`), not the sample's seed plus a constant. `--part check` found the 5,760 derived seeds distinct and no two of the 2,304 samples and fresh samples sharing a regressor, instrument, first-stage shock or structural error. The trial runs (`--trial`) use seed indices of 1,990,000 and above |
| Phase 24, the searches | `random_state = derived_seed("phase24/search", i, law, cell, name)` for `s1`, `s2` and `s3`, recorded in `search_seed` (`runs.jsonl`) and `search_seeds` (`arms.jsonl`); the searches run multithreaded, so a search is not reproducible from it (below) |
| Phase 24, the analysis | the data of each run and of its fresh sample from their derived seeds; the baselines, the folds of the penalized sieve, the tuned kernel IV and the RKHS estimator as in Phase 18, with the derived seed in place of the run's seed; the stable check and the elasticity have no draws |
| Phase 25, the trials | trial seed indices of 1,990,000 and above (1,990,100 and above for the penalized sieves, 1,990,200 and above for the generation study), which no evaluation uses; samples drawn by `simulate_multi` with the tag "phase25" |
| Phase 26, the samples | seed indices 0–11 for each of the nine laws of each d in each of its six cells. The generator of a sample is seeded by the SHA-256 digest of the text `phase26\|law\|cell\|d\|n\|index\|sample` (`symiv.dgp.multi.simulate_multi` with the tag "phase26"), and that of its fresh sample by the same text ending in `fresh`, so every sample is an independent draw, also of the samples of earlier phases. The refits, folds and splits of a sample, and the baselines, use `derived_seed("phase26/work", index, law, cell, d, n)`. `--part check` found the 3,888 hashed seeds and the 13,608 derived seeds distinct, no two of the 3,888 samples and fresh samples sharing their regressors, instruments, first-stage shocks or structural errors, and the largest correlation between the first instruments of two samples, and between their errors, below 6/√n at every n (`phase26/draws_check.md`). The trial runs (`--trial`) use seed index 1,990,500 |
| Phase 26, the laws | generator seed 20261211 for the random laws (`RANDOM_SEED` in `phase26.py`) and 20261212 for the laws outside the class (`OUT_SEED`); the test that a law is or is not reproduced by the library or a template starts its fits from seed 1; the fixed laws have no draw |
| Phase 26, the searches | `random_state = derived_seed("phase26/search", index, law, cell, d, n, name)` for `c1`, `c2` and `c3` (on the first step) and, at n = 1,000, `y1`, `y2` and `y3` (on y, the arm O), recorded with each search; the searches run multithreaded, so a search is not reproducible from it (below) |
| Phase 27, the samples | seed indices 0–11 for each of the nine laws of d = 2 at each of the four levels π = 0.15, 0.25, 0.4, 0.6 (n = 1,000, homoskedastic). The generator of a sample is seeded by the SHA-256 digest of `phase27-pi<π>\|law\|hom\|2\|1000\|index\|sample` (the fresh sample: `…\|fresh`); the refits, folds, splits and baselines use `derived_seed("phase27/work", index, law, "hom", 2, 1000, π)` and the searches `derived_seed("phase27/search", index, law, "hom", 2, 1000, π, name)`, with π written as text ("0.15"). `--part check` found the 864 hashed seeds of the phase, the 216 of the point π = 1 and the 1,728 derived seeds distinct, no two of the 1,080 samples and fresh samples sharing an array, the largest correlations 0.149 (instruments) and 0.141 (errors) against the bound 0.190, and mean first-stage R² of 0.0238, 0.0588, 0.1408 and 0.2662 at the four levels (`phase27/draws_check.md`). The trial runs use seed index 1,990,500 |
| Phase 28, the application | no simulated samples: the survey sample. The first step, library, refits and report of a unit use `derived_seed("phase28/work", share, sample)`, its searches `derived_seed("phase28/search", share, sample, name)` for `c1`, `c2`, `c3`; the split of the sampling units into halves uses `derived_seed("phase28/split")` and a smoke-test subsample `derived_seed("phase28/rows", N)`. `--part count` found the 97 derived seeds distinct |
| Phase 29, the candidate records | no new draw: each sample of Phases 26 and 27 is drawn again from its hashed seed, and the first step and the sieve are fitted with the work seed of the original run; the record checks that the seed text is that of the run record and that the error of the first step equals that of the analysis record |
| Phase 30, the samples | seed indices 12–19 (Phases 26 and 27 used 0–11) for each of the nine laws of each d in each of the nine main cells, and for the nine laws of d = 2 at π = 0.4 and 0.6. The generator of a main-cell sample is seeded by the SHA-256 digest of `phase30\|law\|hom\|d\|n\|index\|sample` (the fresh sample: `…\|fresh`), that of a weak-cell sample by `phase30-pi<π>\|law\|hom\|2\|1000\|index\|sample`; the refits, folds, splits and baselines use `derived_seed("phase30/work", index, law, "hom", d, n)`, with π as text ("0.4") added in the weak cells. `--part check` found the 1,606 hashed seeds of the design and the trial distinct from one another and from the 4,798 of the design and trial units of Phases 26 and 27, the 3,212 derived seeds distinct from one another and from the 15,491 of those phases, no two of the 1,584 samples and fresh samples sharing their regressors, instruments, first-stage shocks or structural errors, none in common with the 4,752 design samples and fresh samples of Phases 26 and 27, the largest correlations below 6/√n at every n, and mean first-stage R² of 0.1376, 0.2617 and 0.5002 at π = 0.4, 0.6 and 1 (`phase30/draws_check.md`). The trial uses seed index 1,990,530 |
| Phase 30, the searches | `random_state = derived_seed("phase30/search", index, law, "hom", d, n, name)` for `c1`, `c2` and `c3`, with π as text before the name in the weak cells, recorded with each search; the searches run multithreaded, so a search is not reproducible from it (below) |
| Phase 31, the samples | seed indices 20–27 (Phases 26 and 27 used 0–11, Phase 30 used 12–19) for each of the nine laws of each d in the heteroskedastic cell at n = 1,000. The generator of a sample is seeded by the SHA-256 digest of `phase31\|law\|het\|d\|1000\|index\|sample` (the fresh sample: `…\|fresh`); the refits, folds, splits and baselines use `derived_seed("phase31/work", index, law, "het", d, n)`. `--part check` found the 444 hashed seeds of the design and the trial distinct from one another and from the 6,404 of the design and trial units of Phases 26, 27 and 30, the 888 derived seeds distinct from one another and from the 18,703 of those phases, no two of the 432 samples and fresh samples sharing their regressors, instruments, first-stage shocks or structural errors, none in common with the 6,336 design samples and fresh samples of Phases 26, 27 and 30, the largest correlations below 6/√n, a mean first-stage R² of 0.5013 and a mean slope of ln\|u\| on the standardised sum of the instruments of 0.5016, where the cell has 0.5 (`phase31/draws_check.md`). The trial uses seed index 1,990,531 |
| Phase 31, the searches | `random_state = derived_seed("phase31/search", index, law, "het", d, n, name)` for `c1`, `c2` and `c3`, recorded with each search; the searches run multithreaded, so a search is not reproducible from it (below) |
| Phase 32 | no new draw and no search: the first step of each run is refitted with the work seed that the run record of Phase 28 holds, and the record checks that it has the dimensions of the original (`cf_info_ok`) |
| Phase 33, exploratory | no search. `--part diag` and `--part lm2` draw each of the 3,384 samples of Phases 26, 27, 30 and 31 again from its hashed seed and refit the first step and the sieve with the work seed of its candidate record; the record checks that their standard deviations are those of the candidate record (`sd_ok`). `--part nonpar` draws 756 samples of its own: seed indices 0–3 for each of the 27 laws at n = 1,000 under the tag `phase33-explore` (108 homoskedastic draws, whose error is rescaled by a function of the instruments for each of seven forms, so that the forms share regressors, instruments and shocks), with the work seed 330000 + index. These draws are exploratory and no test uses them |
| Phase 34, the samples | seed indices 28–35 (Phases 26 and 27 used 0–11, Phase 30 used 12–19, Phase 31 used 20–27) for each of the nine laws of each d. The generator of a sample is seeded by the SHA-256 digest of `tag\|law\|cell\|d\|n\|index\|sample` (the fresh sample of Part F: `…\|fresh`) with the tag `phase34-N-<form>` in Part N and `phase34-F-<cell>` in Part F and the cell `hom` or `het` as the simulator names it; the forms `even` and `sign` are homoskedastic draws under their own tags, rescaled, so no two forms or cells share a draw. The refits, folds, splits and baselines use `derived_seed("phase34/work", index, law, cell, d, n)` in Part F and `derived_seed("phase34N/work", index, law, tag, d, n)` in Part N. `--part check` found the 5,373 hashed seeds of the phase (the design of both parts, the trial and the exploratory draws) distinct from one another and from the 6,956 of the design and trial units of Phases 26, 27, 30 and 31 and of the exploratory draws of Phase 33, the 6,681 derived seeds distinct from one another and from the 19,591 of those phases, no two of the 4,536 samples and fresh samples (3,240 of Part N, 1,296 of Part F) sharing their regressors, instruments, first-stage shocks or structural errors, none in common with the 7,686 earlier samples drawn again (those of Phases 26, 27, 30 and 31, the 108 of Phase 33 and the 810 exploratory draws of this phase), the largest correlations below 7/√n at every n, a mean first-stage R² of 0.5004, mean slopes of ln\|e\| on the standardised sum of the instruments of 0.0002, 0.2514 and 0.5007 where the forms have 0, 0.25 and 0.5, and the errors of the forms `even` and `sign` as those forms say (`phase34/draws_check.md`). The trial uses seed index 1,990,534; the exploratory draws of `--part exploratory` use seed indices 0 and 1 under the tags `phase34-exploratory-<form>` |
| Phase 34, the searches | `random_state = derived_seed("phase34/search", index, law, cell, d, n, name)` for `c1`, `c2` and `c3`, recorded with each search; the searches run multithreaded, so a search is not reproducible from it (below). Part N runs no search |
| Phase 35 | no search. The application (`--part records`, `--part check`): no new draw; the first step of each run is refitted with the work seed that the run record of Phase 28 holds, as in Phase 32, and the record checks it against the record of Phase 32 (`cf_info_ok`, `sd_cf_ok`, `functionals_cf_ok`, `holdout_cf_ok`). The calibration (`--part null`): the generator of draw i of a share, sample (`full`, `half1`) and scheme (`A`, `B`, `C`) is seeded with `derived_seed("phase35/null", share, sample, scheme, i)`, i = 0 to 24, recorded with each draw (1,200 seeds, all distinct); the first step of every draw is fitted with the work seed of the run. The toy design (`--part toy`): `np.random.default_rng(seed)` with seeds 0 to 39 for each of the eight cells, so the four noise levels of one n share their regressors, instruments and shocks and differ in the scale of the noise; the first step is fitted with seed 3 |
| Phase 36 | no search. The used samples are drawn again by the seeds of their own phases: `phase36_strength.py` checks each against the F on the basis in its candidate record (equal in all 4,032, the largest difference 1.1e-11), `phase36_listfirst.py --part pairs` against the standard deviation of the outcome, and `--part onereg` against the errors of the records of Phases 17, 18 and 24. The bootstrap over laws and samples of `--part tables`: 2,000 replicates, seed 36. `phase36_inference.py`: the split of a sample by `derived_seed("phase36/split", …)` and its fits by `derived_seed("phase36/work", …)` of the labels of the sample; the new samples of `--part verify` by the tag `phase36-verify`, indices 0 to 199 at n = 1,000, with the points of evaluation from the tag `phase36-verify-points`; the noise-free samples of `--part pseudo` by the tag `phase36-pseudo`; the resamples of `--part boot` by `derived_seed("phase36/boot", …)`. On the application: `phase36_enigh_distance.py` and `phase36_enigh_check.py` fit with the work seeds of the run records; the 100 resamples of `phase36_enigh_distance.py --part boot` by `derived_seed("phase36/enigh-constants-boot", "food_away")`; `phase36_enigh_weights.py` fits at the tuning of the record, with nothing drawn, and its resamples of the primary sampling units use `derived_seed("phase36/enigh/weights", share)` |
| Phase 37, the laws | `phase37_laws.py` draws group A with `numpy.random.default_rng([20261220, d])`, group B with `phase25_common.draw_random_laws(d, count, seed=20261221)` and group C with `phase25_common.out_laws(d, seed=20261222, per_family=2)`; the seeds are recorded in `laws_d1.json` to `laws_d3.json`. The laws are committed, the program refuses to overwrite them, and no step of the chain draws them again; whether a second draw gives the same laws was not checked |
| Phase 37, the samples | seed indices 0, 1 and 2 for each of the 54 laws in each of the six cells (the trial: seed index 1,990,537). The generator of a sample is seeded by the SHA-256 digest of its labels (`symiv.dgp.multi_designs.simulate_design`: the tag `phase37-<cell>`, the law, the design, d, n, the seed index and `sample` or `fresh`), recorded as `seed_text` in its formula record. The refits, the folds, the baselines and F use `derived_seed("phase37/work", index, law, cell, d, n)`, the bootstrap of F `derived_seed("phase37/boot", …)` with the same labels, and the searches `derived_seed("phase37/search", index, law, cell, d, n, name)` for `c1`, `c2` and `c3`, which run multithreaded and are not reproducible from it (below). `--part count` finds the 1,968 hashed seeds of the design and the trial distinct and the 4,920 derived seeds distinct (run again on 21 December; it draws nothing); `--part check` finds no two of the 1,944 samples and fresh samples sharing their regressors, instruments, first-stage shocks or errors (`phase37/draws_check.md`). The intervals over laws of the analysis: 2,000 draws with seed 20261220. The pilot (`phase37_designs.py`) draws under the tag `phase37-pilot` on the laws of Phase 26. The check at n = 32,000 (`phase37_checkn.py`) draws one sample per law and design at seed index 0 under the tag `phase37/checkn` (samples that are not those of the evaluation) and fits the first step with `derived_seed("phase37/checkn", d, law, cell)`. The searches run again by `phase37_seeds.py` (development) use `derived_seed("phase37/seeds", run, index, law, cell, d, n, name)` on the samples and `derived_seed("phase37/seeds", "app", run, share, name)` on the application, for runs 1 and 2; like every search, they are not reproducible from these seeds. The development on the 971 samples (`phase37_cfdev.py`) draws them again from their seeds, refits F with the work seed of each sample and the saved fronts, ranks the library for the formula that ignores the endogeneity with the same seed, and draws the resamples of the spline's bootstrap by `derived_seed("phase37_cfdev/spline", index, law, cell, d, n)`; the check on each sample (`phase37_splinej.py`) fits the first step with the work seed; the intervals with less smoothed splines (`phase37_splineci.py`) draw their resamples by `derived_seed("phase37_splineci", name, index, law, cell, d, n)`, `name` u1 or u2 |
| Phase 38, the laws | `phase38_laws.py` draws groups A, B and C by the generator of Phase 37 with the seeds 20261231, 20261232 and 20261233, recorded in `laws_d1.json` to `laws_d3.json` and in `laws.json`; group N is computed from group A. The laws are committed, the program refuses to overwrite them, and no step of the chain draws them again; whether a second draw gives the same laws was not checked |
| Phase 38, the samples | seed indices 0 and 1 for each law in each of its cells (the trial: seed index 1,990,538). The generator of a sample is seeded by the SHA-256 digest of its labels (`symiv.dgp.designs38`, by `symiv.dgp.multi.hashed_seed`: the tag, the law, the design, d, n, the seed index and the purpose). The refits and F use `derived_seed("phase38/work", index, law, cell, d, n)`, the bootstrap of F `"phase38/boot"`, the split of the sample `"phase38/split"` and the bootstrap on the split `"phase38/split-boot"`, with the same labels, and the searches `derived_seed("phase38/search", index, law, cell, d, n, name)`, which run multithreaded and are not reproducible from it (below). `--part count` stops if the seeds are not distinct, and `--part check` if the check of the draws fails (`phase38/draws_check.md`) |
| Phase 39 | every seed is the first four bytes, as an integer, of the SHA-256 digest of a text made of the tag `phase39`, the sample, the share, the unit and the purpose; the purposes are `work`, `c1`, `c2`, `c3` (the searches), `boot`, `spline` and `split`. The searches run multithreaded and are not reproducible from their seeds (below). `--part count` lists the units and their seeds and fits nothing |
| Pilot weight | the folds that choose the pilot's sieve dimension use seed 0 (`symiv.gmm.pilot_weight`) |

**Searches.** PySR runs multithreaded (`parallelism="multithreading"` in `symiv.search.SEARCH_DEFAULTS`; the thread
count is PySR's default `PYTHON_JULIACALL_THREADS=auto`, all logical cores, or the value set for a shard). Phases 2
to 6, except the Engel application, and the Phase 8 searches pass no `random_state`. PySR is deterministic only with `deterministic=True`,
`parallelism="serial"` and a fixed `random_state`, which would have multiplied the search time; so **the Pareto fronts
are not bit-reproducible**, with or without the `random_state` that Phases 6 (Engel) and 7 pass. A rerun gives
different candidate formulas and therefore different recovery, coverage and beater rates. The rates are reported with
95% Wilson intervals in every summary; the 15 headline cells have 50 seeds (intervals of ±7 to ±14 points), the other
cells 12 or 20. The 748 searches of Phase 12 are made by the same function as those of Phase 4 (`phase4.run`), so
they are not seeded either: a rerun of `phase12.py --part search` gives other fronts, and the counts of README
§12.11, the decision between the candidate sets included (253 against 242 runs, p = 0.33), reproduce in
distribution. The single search of `phase12_ak.py` is stochastic in the same way; its front is saved in
`phase12/ak_method_front.json`, and the script reuses it when the file is present. The 456 searches of
`phase13_reruns.py` are unseeded by design: the experiment measures how much the selected formula and the verdict
vary between executions of the search on the same data, so a rerun of it gives other fronts and reproduces
`phase13/reruns.md` in distribution. Its searches ran with 2 Julia threads per worker process, where Phase 12 ran one
process with PySR's default; the number of threads is not a setting of the search. `phase13_union.py` runs no
search, but it reads the fronts of those repeated searches, so after a rerun of `phase13_reruns.py` its rows change
with them. The 708 searches of `phase14.py --part run` are made by `phase4.run` as well, with the plain generator
and no `random_state`: a rerun gives other fronts, and the counts of README §12.13 reproduce in distribution. Its
laws do not: `--part laws` is seeded, takes the trees in their order of drawing whatever the number of worker
processes, and is expected to give `phase14/laws.json` again with the pinned NumPy. A first draw in one process,
stopped after nineteen random laws, gave the same nineteen as the draw with 4 workers that wrote the file; a second
complete draw was not made. The 512 searches of `phase15.py --part run` are made in the same way
(`phase14.search_task`, which calls `phase4.run` with the plain generator and no `random_state`): a rerun gives
other fronts, and the counts of README §12.14 reproduce in distribution. Its `--part laws` is seeded and has no
screening, so it is expected to give `phase15/laws.json` again with the pinned NumPy; a second draw was not made.
Given the records, the rest of Phase 15 is deterministic: `--part analyse`, `--part report`, `phase15_tables.py`,
`phase15_exploration.py` and `phase15_enigh.py` use no unseeded randomness. `phase15_exploration.py` was run twice
and wrote byte-identical `exploration.jsonl` and `exploration.md`; the other steps were not run a second time.
The 384 searches of `phase16.py --part run` are made by the same function (`phase14.search_task`, no
`random_state`): a rerun gives other fronts, and the counts of README §12.15 reproduce in distribution. Phase 16
draws no laws. Given the records, the rest of it is deterministic: `--part analyse` (`phase15.analyse_task`),
`--part report` and `phase16_tables.py` use no unseeded randomness; none of the three was run a second time on the
committed records.
The searches of `phase17.py --part run`, 1,420 plain and 320 distilled, are made by the same function
(`phase14.search_task`, no `random_state`): a rerun gives other fronts, and the counts of README §12.16 reproduce
in distribution. The second searches of the cell `strong` are unseeded by design, as those of `phase13_reruns.py`:
they measure what a repetition of the search changes on the same sample. Its `--part laws` is seeded and has no
screening, so it is expected to give `phase17/laws.json` again with the pinned NumPy; a second draw was not made,
and the script refuses to draw when the file is in place. Given `runs.jsonl`, everything downstream of it is
deterministic: the scoring of `--part run`, `--part analyse`, `--part report`, `phase17_sensitivity.py` and
`phase17_tables.py` use no unseeded randomness. `phase17_size.py` runs no search and reads no record: its samples,
fits and statistics are seeded, so a rerun is expected to give the rows of `size.jsonl` and the table of `size.md`
again exactly. None of these steps was run a second time on the committed records. The three searches of
`phase17_enigh.py --part search` pass `random_state` 0 and run multithreaded, so their fronts are not
bit-reproducible; they are saved in `enigh_use.json` (`fronts`), and given the saved fronts the analysis, the
bootstrap and the report are deterministic. Its front for all households is the one saved by Phase 10 in
`phase10/enigh.json`.
The 2,560 searches of `phase18.py --part run` pass no `random_state`: the three squared-error searches of a sample
are unseeded by design, since the final procedure pools three independent executions of the search on the same
data. A rerun gives other fronts, and the counts of README §12.17, the scoring of the fifteen expectations
included, reproduce in distribution. Its `--part laws` is seeded and is expected to give `phase18/laws.json` again
with the pinned NumPy; a second draw was not made, and the script refuses to draw when the file is in place. Given
`runs.jsonl`, the scoring of `--part run`, `--part analyse`, `--part report`, `phase18_expectations.py` and
`phase18_byseed.py` use no unseeded randomness; none was run a second time on the committed records, except that the
report was written twice (§8). Phases 19, 21 and 22 run no search and their draws are seeded, so given the records of
Phases 12 to 17 a rerun is expected to give their rows again; none was run a second time. Of Phase 20, the weighted
search passes `random_state` 0 and runs multithreaded, and the five searches of `phase20_stability.py` are unseeded
by design (they measure what a repetition of the search changes on the survey sample); the six fronts are saved in
`phase20/weighted_front.json` and `phase20/stability_fronts.json`, and given them the rest of Phase 20 is
deterministic.
The 3,456 searches of `phase24.py --part run` pass a `random_state` derived from the labels of the sample and of
the search, and run multithreaded, so their fronts are not bit-reproducible either: the seed fixes the starting
state of the search's generators and makes the three searches of a sample start differently, and nothing more. A
rerun gives other fronts, and the counts of README §12.22, the scoring of the six expectations included, reproduce
in distribution. The samples do not depend on the searches: they are drawn from the derived seeds, so `--part
check` and the data of every run are expected to come out as committed with the pinned NumPy. Given `runs.jsonl`,
the scoring of `--part run`, `--part analyse`, `--part report` and `--part expectations` use no unseeded
randomness; none was run a second time on the committed records.
The searches of `phase26.py --part run` (7,776), `phase27.py --part run` (1,296), `phase28_enigh2.py --part run`
(72), `phase30.py --part run` (2,376), `phase31.py --part run` (648) and `phase34.py --part run` (1,944) pass a `random_state` derived from the labels of the sample or unit and of the search, run multithreaded with 2
Julia threads per worker process, and are not bit-reproducible, as those of Phase 24. Each front is written to the
script's `search_cache/` folder when its search ends, and a run in which that file is in place reads the front from
it instead of searching again, so a rerun from an empty results folder gives other fronts and reproduces the counts
of README §12.23 to §12.25, §12.27, §12.28 and, for the full samples, §12.31, the scoring of the expectations included, in distribution, while a rerun with the cache
in place repeats every downstream number. The samples of Phases 26, 27, 30, 31 and 34 do not depend on the searches: they are
drawn from their hashed seeds, so `--part check` is expected to come out as committed with the pinned NumPy (the job
of each phase reruns it at every start and stops if it fails). Phase 26 draws its random laws once, with seeded
generators and a seeded containment test; a second draw was not made, and the script refuses to draw when
`phase26/laws.json` is in place. Given the fronts, the refits, the selection, the report, the analysis, the reports,
the tables and the figures use no unseeded randomness. Of Phase 28, the run and the analysis were each made once
(their logs show one invocation), and neither was run a second time on the committed records.
Of Phases 26 and 27, the check of the draws was run at each start of the job (twice for Phase 26; for Phase 27 once
before its specification was committed and once by its job, which wrote the same file); the run of Phase 26 was
made in two sessions, the second resuming from the records of the first, and each sample has one record; the second
pass of the run of Phase 27 found every sample done; and each analysis was made once (its log shows one
invocation). Of Phase 30, the check, the run and the analysis were each made once by its job (one start in
`phase30/logs/chain_start.txt`, one pass in `run.log`), and so were those of Phase 31
(`phase31/logs/chain_start.txt`, `run.log`) and the check, the two runs and the analysis of Phase 34
(`phase34/logs/chain_start.txt`, `runN.log`, `run.log`). Part N of Phase 34 runs no search, so its records and the
six expectations on them (N1 to N6) are expected to come out as committed with the pinned NumPy; they were not
computed a second time. The parts of Phase 33 were each run once as far as is known (no log was kept), and its
records depend on the searches only through the candidates of the earlier phases; the candidate records of Phase 29 were written once, 12 by a
first call and 2,364 by its job, and each sample has one record. Phase 35 runs no search and uses no unseeded randomness: its check, its calibration draws, its toy samples and the adapted LM2 and x2 of its records are functions of the data, of the work seeds of Phase 28 and of the seeds of the table above, and are expected to come out as committed with the pinned NumPy; its R3 depends on the searches of Phase 28 through the selection and the verdict that Phase 32 recorded. Phase 36 runs no search and uses no unseeded randomness either: its strength statistics, the draws of its check of the variance formula and the splits of its samples do not depend on a search; its rules, its one-regressor recomputation and the same-sample intervals are functions of the candidates recorded by the earlier phases. None of its parts was repeated on the committed code to check this. How often each was run is not known, since no log was kept: the docstring of the script says that the code was tried once on the data before the adaptation was approved, with the output unread and deleted, and that scheme C of the calibration was added after the toy design, and the committed `null.jsonl` and `toy.jsonl` are each one pass of the final code (§8). The logs of the report, the figures and the scoring of the expectations are overwritten at each
invocation and do not show how often those steps were run; given the records they are deterministic.

**Everything after the search is deterministic.** The run records store every front as SymPy strings (`fronts`),
and every later stage (the pilot fit and its weight, refits by GMM with seeded starts, selection, metrics, the
diagnostic, inference on fresh samples, the reports) reads those strings and uses no unseeded randomness.

What was verified, and with which statistic:

- **With the pilot robust weight (the committed results).** `phase8_commonscale.py` computes the pilot-weight
  selection separately from `phase4_analysis.py`, from the same fronts, and the two agree on recovery in 9,992 of
  9,992 (run, candidate set, rule) comparisons (`phase8/summary.md` §1); the two computations differ only in where
  the second-step minimization starts. A second, byte-for-byte recomputation of the committed pilot-weight files
  on the original machine was not made: each analysis was run once.
- **With the two-step statistic (the results before the change, on 2026-10-02).** The report scripts
  (`phase2_report`, `phase3_report`, `phase4_report` including both figures, `phase5_report`, `phase6_simulated
  --part report`, `phase7_budget --part report`) and `phase5_discrete.py` rewrote their committed outputs byte for
  byte; `phase4_analysis.analyze` on saved fronts returned rows identical to the committed rows; `phase6_engel.py
  --reanalyze` rewrote `engel.json` and `engel.md` identically except the `seconds` field, which records wall time;
  `phase5_identification.py --recompute` and `phase6_simulated.py --part analyze --recompute` rewrote their files
  with exactly the committed rows, in a different row order because the workers finish in a different sequence
  (§5.5 says how to compare). The code path is the same now except for the weight, so the same is expected of the
  pilot-weight results, but it is an expectation and not a check that was run.
- **Phases 2 and 3** are unchanged since 2026-10-02: their run records and summaries are the committed ones, and
  `phase2_report.py` and `phase3_report.py` rewrite the summaries from the records.

Across machines, BLAS libraries can change the last digits of refitted constants; the summaries round to one or two
decimals and are expected to match exactly. Data-only statistics, listed in §5.7 as anchors, do not depend on the
search and must match in any replication.

**Phase 3 baselines** also use seeded NumPy and torch generators (`torch.manual_seed(seed)` in `deepiv.py`); with a
fixed seed, torch on CPU repeats a training run on the same machine, while across machines the floating-point
summation order can differ.

---

## 4. Code

### 4.1 The package `src/symiv/`

| Module | Role (README section) |
|---|---|
| `dgp/` | laws and designs D1–D6 and D9; `simulate(design, law, n, seed)` returns y, X, Z, the law and the hidden parts (§8.1, §8.2) |
| `criteria/` | spline and polynomial instrument bases, Nyström features, the criterion ‖A′r‖²/n with K ≈ n^{1/3} (§6.2) |
| `gmm.py` | GMM refit with bounded constants and seeded starts; Hansen's J with a weight given by the caller and shared by all candidates (`pilot_weight`, then `fit_gmm(..., weight=W)`: the selection statistic) or with the candidate's own two-step weight (`weight=None`: estimation of the selected formula, the baselines, Phases 2–3) (§6.3) |
| `selection.py` | MMSC and BIC + structure over a candidate set, with the defaults `WEIGHT = "robust"` and `STRUCTURE = 0.5`; `select_mmsc(..., weight=None, structure=0.0)` is the rule of Phases 2–3; least-squares selection for plain SR (§6.3) |
| `recovery.py`, `metrics.py` | form recovery (the constants of a law are counted on its tree, `law.recovery_constants`), SRBench's SymPy check; function, extrapolation and elasticity errors; implied constants (§8.1) |
| `diagnostics.py` | success / search failure / statistical failure (§7) |
| `identification.py` | first-stage F, AR intervals, the formula confidence set, the verdict (§6.4; THEORY §3.2) |
| `templates.py` | 11 economic shapes with free constants, scored like any candidate (§11, §12.6) |
| `search.py`, `julia/moment_loss.jl` | PySR wrappers; the moment loss evaluated in Julia (§6.6) |
| `baselines/` | fixed forms (oracle and wrong-form IV), sieve 2SLS, KIV, DeepIV, library IV, distillation, control-function SR, SRIT-style (§12.2) |
| `baselines/mliv.py` | three further baselines with one signature: kernel IV with tuned bandwidths and penalties (`fit_kiv_tuned`), an RKHS minimax estimator (`fit_rkhs_minimax`) and DeepIV with a time limit (`fit_deepiv_timed`); their defaults were chosen on trial seeds 900 to 902. Phase 18 computes the first two (§12.17) |
| `reduced_form.py` | the control-function deviation of a formula, the reduced-form check of the amended verdict (§12.14). Its code is unchanged since Phase 15, so that the saved records can be recomputed as they were made |
| `reduced_form_stable.py` | the same deviation with a projection that drops the rounding-error directions of the nuisance matrix (`control_function_deviation_stable`), with optional weights and clusters (§12.21; §8 says what the defect is) |
| `reduced_form_weighted.py` | the deviation with survey weights and clusters (`weighted_control_function_deviation`), used by the weighted Engel curve (§12.19) |
| `envelope.py` | the guards of the report as a function (`report_guards`), the Anderson–Rubin objective of a form, and the range of a functional (a value, a derivative, an elasticity, a distance) over the constants that the statistic accepts (`accepted_starts`, `functional_range`, `form_range`); the range is found by a multistart search, so it is an inner approximation (§12.18, §12.19) |
| `domain.py` | whether a formula is defined, finite and differentiable on the range of the data, with the derivative on each side of a kink (`check_domain`, tolerance 0.01) (§12.19) |
| `rank_guard.py` | the numerical rank of the instrument matrix and of the Jacobian of the moments, the effective number of parameters, and a flag that turns the verdict into "not testable" when the test has no degrees of freedom (`guard_report`, tolerance 1e-8) (§12.19) |
| `derived_seeds.py` | seeds derived from labels (`derived_seed`, `seed_sequence`, `all_distinct`): the SHA-256 digest of the labels written as JSON is the entropy of a `numpy.random.SeedSequence`, whose first word is reduced to an integer between 10,000,000 and 2^31 − 1, so that every sample of an experiment has its own draws; the reduction can collide, so a caller checks that its seeds are distinct (§12.22) |
| `elasticity.py` | the elasticity d log f / d log x at given points, as the central difference of log f in log x with step 0.01, undefined where f is not finite or not positive at one of the three points or not above a floor (`elasticity`) (§12.22) |
| `dgp/multi.py` | the design with d endogenous regressors of Phases 25 to 27 (`simulate_multi`): log X_j = π S_j + v_j with correlated instruments and first-stage shocks, an error confounded with the sum of the shocks, and an optional heteroskedastic factor; each sample's generator is seeded by the SHA-256 digest of its labels and a tag (§12.23, §12.24) |
| `criteria/multi.py` | instrument functions for several regressors with a number of moments that stays small at small n (`multi_criterion`); with one instrument column it is the criterion of the evaluations with one regressor (§12.23 to §12.25) |
| `library_compose.py` | the compositional library: an aggregator (sum, product, CES, min, max and others) applied to one univariate block per regressor, every constant free (73, 245 and 1,715 forms at d = 1, 2, 3), and its ranking by least squares to a target (`prescreen`) (§12.23) |
| `library_screen.py` | a cheaper two-stage pre-screen of the library for three regressors (`FAST`), used by Phase 26 at d = 3; its tests check that it keeps the listed laws of d = 3 (§12.23) |
| `templates_multi.py` | the templates for d ≥ 2: eight textbook forms of production and demand analysis with one free constant per occurrence (`templates_for`) (§12.23) |
| `baselines/multi.py` | the baselines for d ≥ 1 regressors, each tuned by a rule that depends on the sample alone: the additive and tensor sieves, the penalized P-spline sieve, kernel IV and RKHS minimax on d columns, the control-function spline (`fit_control_function`, the first step of Phase 26) and the Cobb–Douglas and translog 2SLS (§12.23) |
| `baselines/multi_exog.py` | the control-function spline with residual splines for the endogenous regressors only (`fit_control_function_exog`): the first step of Phase 28, where household size is exogenous and its first-stage residual is rounding noise (§12.25) |
| `reduced_form_multi.py` | the reduced-form check of `reduced_form_stable.py` for d ≥ 1 regressors, under an additive control function (`control_function_deviation_multi`); for d > 1 it is recorded and is not part of the verdict (§12.23) |
| `metrics_multi.py` | the errors of an estimate with d ≥ 1 regressors from its values: the function, the partial derivatives in log x, the elasticities, returns to scale (`multi_errors`), and the gradient in log x (`log_gradient`) (§12.23 to §12.25) |
| `selection2.py` | the distance rule tested in Phases 30 and 31, applied after the fact in Phase 32 and used unchanged in Phases 34 and 35, on candidate records with the keys `score`, `J`, `p`, `nodes`, `fitted` and `dist_cf`: `select_original` (the rule of Phases 26 and 27: the smallest score, then fewer constants, then fewer nodes), `select2` (S2: the score plus `LAMBDA` ln(n) dist_cf², `LAMBDA = 50`), `verdict2` (V2: J at most the 1 − `LEVEL` quantile of chi-square(K − p), `LEVEL = 0.05`, and dist_cf at most `TAU = 0.1`) and `j_critical`. The constants were chosen on the samples of Phases 26 and 27 and are fixed in the file; it has no test file of its own (§12.26 to §12.29) |
| `extcf.py` | the extended control function, the test of the control-function condition and the estimate reported behind it, tested in Phase 34: `products` (v_j z_k and v_j (z_k² − 1) for every regressor j and instrument column k, with v_j divided by its standard deviation and z_k standardised: 2 d q columns), `fit_extended` (the first step by `fit_control_function` of `baselines/multi.py` with the given seed, the statistic LM2, n R² of its residual on the products with the regression's design partialled out, and x2, the part in the regressors of the same regression with the products among its controls), `rejects` (the chi-square p-value of LM2 with 2 d q degrees of freedom below `LEVEL_LM = 1e-4`), `report3` (R3: the S2 formula of `selection2.py` where V2 is positive; elsewhere x2 if LM2 rejects and the spline if not) and, for the recorded variant Q4, `select2x`, `verdict2x` and `report4` (the distance rule with x2 in the place of the spline where LM2 rejects). LM2 is not robust to heteroskedasticity, on purpose, and its level is the threshold of a rule, not a size. The constants were chosen in the exploration of Phase 33 on used samples and are fixed in the file. The functions are written for samples in which every regressor is endogenous: with an exogenous regressor that is its own instrument, `fit_extended` forms products with a first-stage residual that is rounding noise and does not reproduce the first step of `fit_control_function_exog`; the form adapted to that case, `fit_extended_exog`, is in `experiments/phase35_enigh2_extcf.py` and not in this file. LM2 also treats the first-stage residual as known (README §12.32, the toy design). Its tests are `tests/test_extcf.py` (12 tests, written after Phase 34 and committed with Phase 35) (§12.30 to §12.32) |
| `pcf.py` | the parametric control function: a candidate formula estimated by nonlinear least squares beside the spline of the first-stage residuals, from given starting constants (`control`, `fit_pcf`); explored in Phase 36 (README §12.33) |
| `lackfit.py` | `formula_tests`: the lack of fit of such a fit against the control-function spline and the J test of the instrument moments, with the estimation of the first stage and of the constants in their variances; the docstring has the derivation (README §12.33) |
| `formula_cf.py` | `fit_formula`, the procedure F of the paper in one call: the control-function spline, the candidates (40 library forms, the templates, three searches on the first step), the estimation of each by `pcf`, the smallest BIC, the two tests of `lackfit` at 5% (`decide`), and the report, the formula or the spline; delta-method intervals that take the form as given (`FormulaFit.interval`); exogenous regressors and clustered variances (README §12.33, §12.34) |
| `formula_boot.py` | `reselection_draws`: bootstrap intervals for a functional of the formula of `fit_formula`, with the selection among its five best distinct forms repeated in each of 199 resamples (README §12.33, §12.34) |
| `cfcheck.py` | a check of the control-function condition, written after Phase 37 and not part of `fit_formula`: `spline_j`, the J test of the instruments' moments at the part in log x of the first step (the computation of `lackfit.formula_tests` with the spline in the place of a candidate, the first-stage correction included, and `naive`, the same with the first stage taken as known); `moments_j`, Hansen's J of the linear sieve in the same basis estimated by two-step efficient GMM on the moments alone (clusters allowed), chi-square with K less the rank of A'B. With the same basis it separates two readings of a rejection by the check: if `moments_j` does not reject, the moments admit a function of the basis and the spline is not one, so the condition fails; if it rejects too, no function of the basis satisfies the moments, and the check says nothing about the condition in particular. Its tests are `tests/test_cfcheck.py` (3 tests, of `moments_j`) (README §12.33, §12.34) |
| `dgp/multi_designs.py` | `simulate_design`: the designs `skew` (skewed instruments, a first stage that saturates, Student-t shocks, a confounding nonlinear in the shocks) and `hfs` (a heteroskedastic first stage; the control-function condition fails and the instruments are valid), and `base`, the design of `dgp/multi.py` (README §12.34) |
| `dgp/designs38.py` | the designs of Phase 38, each with one instrument per regressor and valid instruments: `base` (`dgp/multi.py` called as it is, with `pi` and `sigma` as parameters; the control-function condition holds), `hfs` (the heteroskedastic first stage of `dgp/multi_designs.py` with its strength `a` a parameter), `zdep` (the confounding of a regressor varies with its instrument, not monotonically) and `inter` (two or more regressors: the shocks of the first two interact in the confounder, so that no control function additive in the residuals holds); in the last three the condition fails. Seeds as in `dgp/multi.py` (README §11) |
| `baselines/adaptive_npiv.py` | `fit_adaptive_npiv`: the adaptive sieve NPIV of Chen, Christensen and Kankanala, written from their description and the rules of their R package `npiv` without its code; a rival in Phase 37 (README §12.34) |

### 4.2 The scripts `experiments/`

Conventions shared by every script: one JSON line per run, keyed by the run's design, law, n, seed and setting;
a script **skips runs already in its output file**, so an interrupted job resumes and a finished one does nothing
(§5.4 says how to start from scratch); `--shard i --of m` splits a grid over processes; `--limit N` stops after N
runs (for timing); `--workers` sets the analysis processes. Logs of long jobs go to `experiments/phase4/logs/` and
`experiments/phase8/logs/` (git-ignored); those of Phase 11 went to `logs/` at the repository root and to
`experiments/phase11/logs/`, and those of Phase 12 to `logs/phase12-*.log`, those of Phase 13 to `logs/phase13_*` those of Phase 14 to `logs/phase14_*`, those of Phase 15 to `logs/phase15_*`, those of Phase 16 to `logs/phase16_*` and those of Phase 17 to `logs/phase17_*` and `logs/p17enigh_*` (git-ignored); those of Phases 18 to 21 and 24 went to `experiments/phase18/logs/`, `experiments/phase19/logs/`, `experiments/phase20/logs/`, `experiments/phase21/logs/` and `experiments/phase24/logs/`, and those of Phases 26 to 28 to `experiments/phase26/logs/`, `experiments/phase27/logs/` and `experiments/phase28/logs/`, one file per part with the chain's `chain_start.txt` and `chain_done.txt` (git-ignored), and three logs of Phases 21 and 22 are committed next to their records (`phase21/metrics.log`, `phase22_checks/defect_a_run.log`, `defect_a_run2.log`, with `stable_report.log`, a copy of `stable.md`). The trial folders of Phases 14 to 17 are git-ignored; those of Phases 18, 19, 21, 24, 25, 26 and 27 (`phase18/trial/`, `phase19/trial/`, `phase21/trial/`, `phase24/trial/`, `phase25/trial/`, `phase26/trial/`, `phase27/trial/`) and the two smoke tests of Phase 28 (`phase28/smoke/`, `phase28/smoke2/`) are committed, hold runs on trial seeds, on the trial runs of Phase 17 or on subsamples, and are not results; the trial folder of Phase 25 also holds its logs. `phase2.py` and `phase3.py` select with `OLD_RULE` (the two-step statistic,
BIC, no structure term); every other script uses the defaults of `symiv.selection`.

| Script | Does | Reads | Writes | Flags |
|---|---|---|---|---|
| `fetch_data.py` | downloads the four data files (§2) | the URLs | `data/ak91.dta`, `data/engel95.csv`, `data/enigh2022.csv`, `data/orangejuice_yx.csv`, `data/orangejuice_storedemo.csv` | `--only ak`, `engel`, `enigh` or `oj`; `--np-version`, `--bayesm-version` |
| `phase10_enigh.py` | Engel curves on ENIGH 2022, 8 shares × 3 subsamples, weights and tests clustered by primary sampling unit; `--holdout` runs the method on half of the sampling units and tests the selected formula on the other half | `data/enigh2022.csv`, `phase10/enigh.json` (with `--reanalyze`) | `phase10/enigh.json`, `enigh.md`; `enigh_holdout.json`, `enigh_holdout.md` | `--shares`, `--subsamples`, `--reanalyze`, `--holdout` |
| `phase10_oj.py` | The shape of demand for orange juice, 11 products × 2 sets of controls, clustered by week; `--part independence` repeats the S tests of the textbook and selected forms with the store-weeks treated as independent | `data/orangejuice_yx.csv`, `phase10/runs.jsonl` | `phase10/runs.jsonl`, `independence.jsonl`, `summary.md` | `--part run`, `independence` or `report`; `--brands`, `--specs` |
| `phase11_checks.py` | The ENIGH figure and four checks of the applications of Phase 10, no searches: `--part figure`, `critical` (χ²(K − p) critical values), `holdout` (the hold-out statistic with the estimation error of the constants), `bic` (ln of the number of clusters in the penalty; `--runs oj` does the orange-juice runs only), `bic_verdicts`, `bic_ar`, `optimizer` (the S statistic against the number of starts), `optimizer_set` (the confidence set; `--runs 64` and `--runs 16` redo the near-critical candidates with more starts), `report` | `data/enigh2022.csv`, `data/orangejuice_yx.csv`, `phase10/enigh.json`, `enigh_holdout.json`, `runs.jsonl` | `phase11/parts/<part>.json`; `phase11/checks.md`, `checks.json`; `paper/figures/enigh_food.pdf`, `enigh_food_subsamples.pdf` and PNG copies in `phase11/`. `--part figure` also draws the selection of the method when `phase12/apps_enigh.jsonl` exists, so the figure of the record is drawn after `phase12_apps.py` | `--part` (one or more), `--runs` |
| `phase11_arms.py` | Five candidate sets under the final rule on the saved searches of Phase 9 (the method, templates only, plain + templates, all but templates, distilled + templates), with paired comparisons, the S test of the templates-only pick, the templates with a J test in place of the criterion (computed in `report` from the scored candidates), and Wilson intervals for the tables of the record supplement's Section S18 (Section 5 of the working paper when the script was written, which is the name its output uses; Section 5 of the record is now another section): `--part compute`, `report` | `phase9/runs-*.jsonl`, `phase4/runs-breadth-*.jsonl` and `runs-headline-0.jsonl` (the saved searches), `phase9/analysis.jsonl` (the check against Phase 9) | `phase11/arms.jsonl`, `arms.md` | `--part --workers --limit` |
| `phase11_calibrated.py` | A simulation calibrated to the ENIGH food-at-home sample, three planted laws: `--part A` the clustered S tests of the three forms on 500 replications each; `--part B` the whole method (`phase6_engel.run_one`) on 20 replications each; `--report` | `data/enigh2022.csv`, `phase10/enigh.json` (the selected formula), `phase11/population.json` if present | `phase11/population.json` (the planted constants), `calibrated-A.jsonl`, `calibrated-B.jsonl`, `calibrated.md` | `--part A` or `B`, `--shard --of --limit`, `--report` |
| `phase11_rerun.py` | The units of `phase2.py --part main` (`--part p2`) and of `phase3.py` (`--part p3`) again, same seeds, with every Pareto front saved and every candidate list selected under `OLD_RULE` and under the defaults of `symiv.selection` | | `phase11/rerun-p2-{shard}.jsonl`, `rerun-p3-{shard}.jsonl` | `--part p2 p3`, `--shard --of --deep-threads --limit --out-dir` |
| `phase11_rerun_report.py` | | `phase11/rerun-*.jsonl`, `phase2/runs.jsonl`, `phase3/runs-*.jsonl` (for the comparison with the original runs) | `phase11/rerun.md` | `--dir --out` |
| `phase11_oj.py` | The 22 orange-juice runs of `phase10_oj.py` (controls `promo` and `cross`) again, with the fronts and every scored candidate saved; the selection with ln n and with ln(weeks), the report of each, and the S tests against χ²(K) and χ²(K − p): `--part run`, `report` | `data/orangejuice_yx.csv`; `phase10/runs.jsonl` (for the comparison with the first run, in `report`) | `phase11/oj.jsonl`, `oj.md` | `--part --brands --specs` |
| `phase12.py` | The confirmatory evaluation, specified in its docstring before any of its data were drawn: `--part laws` draws the twelve random laws; `search` runs a plain and a distilled search for each of the 748 runs and saves the fronts (`phase4.run`); `compute` refits and scores every candidate once per run and selects under six candidate sets (c, a, b, f, e, p), with the identification report of the primary set (the menu with a J test is computed in the report from the scored candidates); `report` calls `phase12_report.py` | `phase12/laws.json`; `phase12/runs.jsonl` (for `compute`); `phase12/arms.jsonl` (for `report`) | `phase12/laws.json`; `phase12/runs.jsonl`; `phase12/arms.jsonl`; `phase12/summary.md` | `--part laws`, `search`, `compute` or `report`; `--workers` (default 3), `--limit` |
| `phase12_report.py` | The tables of `phase12/summary.md`; written before any result was read; called by `phase12.py --part report` | `phase12/arms.jsonl`, `laws.json` | `phase12/summary.md` | |
| `phase12_inference.py` | For every one-regressor run, the formula the primary set selected on the run's sample is estimated by two-step GMM on that sample and on an independent one, with delta-method intervals for the function at the quartiles of X and the elasticity at the median, compared with the law; `--report` writes the summary | `phase12/arms.jsonl` | `phase12/inference.jsonl`; `phase12/inference.md` | `--workers` (default 3), `--report` |
| `phase12_oracle.py` | The same intervals when the form is the law's own: log and power laws in D1, D2, D3, 150 fresh samples each. Written after the results of the inference experiment were read | none (simulates) | `phase12/oracle.md` | none |
| `phase12_tables.py` | Formats the rows of five tables from the records, the record supplement's Tables S19, S20 and S21 (`tab:conf-error`, `tab:conf-verdict`, `tab:conf-recovery`) and Tables S14 and S15 (`tab:conf-laws`, `tab:conf-inference`), and writes them between the markers `% BEGIN conf-X` and `% END conf-X` (X = `recovery`, `laws`, `error`, `verdict`, `inference`); also writes the counts quoted in the text. The script looks for each pair of markers in `paper/sections/confirmatory.tex` and in `paper/sections/supp-first.tex`, where the tables by law and of the intervals are since they moved to the record supplement; with the committed records it leaves all five blocks unchanged | `phase12/arms.jsonl`, `inference.jsonl`, `laws.json` | `paper/sections/confirmatory.tex` and `supp-first.tex` (the marked blocks only), `phase12/facts.json` | none |
| `phase12_enigh.py` | The ENIGH food-at-home run across instrument sets (K = 8, 16, 24, 48) and three groups of household size: the saved candidates of the full-sample run scored again, no search | `data/enigh2022.csv`, `phase10/enigh.json` | `phase12/enigh_bases.json`, `enigh_bases.md` | none |
| `phase12_apps.py` | The applications selected again with the plain front and the templates, from the saved searches: `--part run` (parts `fes`, `oj`, `ak`, `holdout`, `enigh`, `calibrated`), `--part report`. No search; what cannot be determined without one (two hold-out shares, one Angrist–Krueger instrument set) is reported as not determined | the four data files; `phase6/engel.json`, `phase6/ak.json`, `phase10/enigh.json`, `enigh_holdout.json`, `phase11/checks.json` (the corrected hold-out statistics), `phase11/oj.jsonl`, `calibrated-B.jsonl` | `phase12/apps_{fes,oj,ak,holdout,enigh,calibrated}.jsonl`; `phase12/apps.md` | `--part run` or `report`; `--only`; `--workers` (default 5) |
| `phase12_ak.py` | The Angrist–Krueger stress test with the candidates of the method: one plain search on the 30,000-observation subsample (skipped if `ak_method_front.json` exists), pooled with the eleven templates; selection and report as in `phase6_ak.py` | `data/ak91.dta`; `phase12/ak_method_front.json` if present | `phase12/ak_method_front.json`, `ak_method.json`, `ak_method.md` | none |
| `phase13_decomp.py` | The three outcomes of the confirmatory evaluation kept apart, for the method (candidate set c) on the one-regressor runs: by group of runs, the runs in which a candidate has the true form and those in which it is selected; the runs whose selected function is within 0.2 sd of the law; the runs reported as concordant and how many of those are within 0.2; the concordant runs with and without the true form among the candidates. A count, no new computation. The record supplement's Table S24 is this file | `phase12/arms.jsonl` | `phase13/decomp.md` (also printed) | none |
| `phase13_band.py` | A 95% uniform (sup-t) band for the sieve-2SLS curve of every one-regressor run of Phase 12, in the manner of Chen and Christensen (2018): the data drawn again from the run's seed, the curve of Phase 12 computed again (`symiv.baselines.fit_sieve_iv` with the run's criterion), a heteroskedasticity-robust sandwich variance of the sieve coefficients, pointwise standard errors on a grid of 100 points between the 5th and 95th percentiles of x, and the critical value from 2,000 Gaussian draws of the coefficients. J is treated as fixed, with no correction for its choice. `--variant cv` (the default) takes the cross-validated J of Phase 12 and the HC0 variance; `Jplus2` takes min(J_cv + 2, 10) and `J10` takes 10 in every run, both with the variance multiplied by n/(n − J). The two variants were added after the first results were read. The band is compared with the law and with the formulas selected by candidate sets c and a. `--check N` reproduces the stored error of the sieve curve for N runs; `--report` writes the summary | `phase12/arms.jsonl`; simulated samples | `phase13/band.jsonl` (`cv`), `band_Jplus2.jsonl`, `band_J10.jsonl`; `phase13/band.md` | `--variant cv`, `Jplus2` or `J10`; `--workers` (default 3); `--limit`; `--check N`; `--report` |
| `phase13_untrimmed.py` | The identification report of Phase 12 with the distance between formulas computed without trimming. `symiv.identification.identification_report` measures the distance of each formula of the confidence set from the selected one with the 5% largest squared differences dropped (`distance`, which the verdict uses) and over the whole sample (`distance_full`); Phase 12 saved the verdict only. The report of candidate set c is computed again for every one-regressor run by the call of `phase12.compute`, with the candidates read from `phase12/arms.jsonl` in their stored order and not scored again, and the verdict is formed a second time with `distance_full` (τ = 0.2). `--check N` compares the report of N runs with `diagnostic` of `arms.jsonl`; `--report` writes the summary | `phase12/arms.jsonl`; simulated samples | `phase13/untrimmed.jsonl`; `phase13/untrimmed.md` | `--workers` (default 2); `--limit`; `--check N`; `--report` |
| `phase13_selfcheck.py` | Three fits of the selected form. The identification report takes as its reference function the two-step GMM refit of the selected form and compares with it the S-minimizing fit of every candidate of another form that the S test does not reject. Two comparisons that the report does not make are made here for the selected formula of candidate set c in every one-regressor run: the S-minimizing fit of the selected form itself against the reference function, and the fit that the selection scored (pilot weight; the function whose error the tables report) against the reference function. The data are drawn again from the run's seed and the first lines of `identification_report` are repeated with its defaults (bound 10, envelope factor 3, cap factor 5, sd floor 0.1). Distances as in the report: root mean square over the sample, trimmed (the 5% largest squared differences dropped) and untrimmed, divided by the sd of the reference function floored at a tenth of that of y. The S statistic is stored next to that of Phase 12 (they are equal in every run); `--report` writes the summary | `phase12/arms.jsonl`; simulated samples | `phase13/selfcheck.jsonl`; `phase13/selfcheck.md` | `--workers` (default 2); `--limit`; `--report` |
| `phase13_poolreport.py` | The identification report for the pool. Phase 12 computed the report for candidate set c only. Here `identification_report` is called for candidate set a (the four sources) on every one-regressor run: the pool's selected formula as the reference, the pool's candidates read from `phase12/arms.jsonl` and not scored again, the data drawn again from the run's seed. Each row has the verdict with the trimmed distance (the report's) and with the untrimmed one, the size of the confidence set, the largest distances, the pool's recovery, error and coverage from `arms.jsonl`, the method's verdict and whether the two selections are the same formula. No search. `--report` writes the summary: the verdicts against the truth under both distances, by group of runs, and the cross-table with the method's verdicts | `phase12/arms.jsonl`; simulated samples | `phase13/poolreport.jsonl`; `phase13/poolreport.md` | `--workers` (default 2); `--limit`; `--report` |
| `phase13_plainsr.py` | The squared-error search with its own pick. Phase 12 saved, for every run, the formula that PySR picks from its squared-error front by its default rule (the one PySR calls "best"), with the constants PySR fitted by least squares (`fronts.plain.pick` in `phase12/runs.jsonl`). The script draws the data of each of the 748 runs again and scores that formula as Phase 12 scores a selection (`symiv.recovery.form_recovered`; `symiv.metrics.relative_error`, the RMS error over the sample in sd of the law), next to the method's recovery and error and the error of the sieve curve read from `phase12/arms.jsonl` (set c; set p, the plain front alone, for the 60 runs with two regressors). One process; it writes the records and the summary in one pass and overwrites both. No search | `phase12/runs.jsonl`, `phase12/arms.jsonl`; simulated samples | `phase13/plainsr.jsonl`; `phase13/plainsr.md` | none |
| `phase13_formulaband.py` | A band for the function from the formula confidence set. For every one-regressor run, the set of functions f_s(·; θ) with s a candidate of set c and θ such that the guarded AR statistic of the report (sample envelope, winsorized weight, as in `identification_report`) is at most the χ²(K) critical value at 0.95; its pointwise envelope on the grid of `phase13_band.py` (100 points between the 5th and 95th percentiles of x) is the band, and the script records whether it contains the law on the whole grid, the share of grid points covered, the half-widths and the largest miss in sd of the law, the number of forms in the set and whether the set is empty. The constants are explored by sampling and not solved exactly: 1,200 normal proposals around the S-minimizing constants at several scales of the Wald standard errors, then two rounds of proposals around the accepted points that are extreme on the grid, from a generator seeded by the run's identity (§3.4). The computed band is therefore an inner approximation: its coverage and its width can only understate those of the exact envelope. No search. `--report` writes the summary | `phase12/arms.jsonl`; simulated samples | `phase13/formulaband.jsonl`; `phase13/formulaband.md` | `--workers` (default 2); `--limit`; `--report` |
| `phase13_weight.py` | Recovery of the form under other weights of the structure term. The criterion is J + p ln n + w · nodes · ln(m) with w = 0.5; `phase12/arms.jsonl` stores for every candidate its score at w = 0.5, its numbers of nodes and constants and whether it has the form of the law, so the selection is made again at w = 0, 0.25, 0.5, 1 and 2 as score(0.5) + (w − 0.5) · nodes · ln(m), with ties broken by constants and then nodes as in Phase 12, for candidate sets c and a. No refit, no data. The summary states that at w = 0.5 the recount gives the stored selection in 688 of 688 runs for each set. Only the form can be recounted: the error of the selected function was stored for w = 0.5 only | `phase12/arms.jsonl` | `phase13/weight.md` | none |
| `phase13_reruns.py` | The search repeated on the same data. A subset of the one-regressor runs of Phase 12, fixed by rule before any result was read (the lowest seeds of each cell: 4 per cell in the grids `fresh` and `held`, 3 in the grid `random`; 152 runs), is searched three more times: `phase4.run` with the plain generator only, the call Phase 12 made without the distilled search, no `random_state`. Each front is scored as candidate set c by `phase12.compute` itself, called with an empty distilled front and an empty library path, with the same refit, criterion and identification report. Repetition 0 in the report is the search of Phase 12. `--check` verifies on three runs that, given the front of Phase 12, the scoring reproduces the record of set c and its report in `phase12/arms.jsonl` exactly; `--count` prints the number of runs in the subset; `--report` writes the summary | `phase12/runs.jsonl`, `phase12/arms.jsonl`; simulated samples | `phase13/reruns.jsonl` (the searches), `reruns_arms.jsonl` (the scoring); `phase13/reruns.md` | `--workers` (default 2); `--limit` (at most this many run-repetition pairs); `--check`; `--count`; `--report` |
| `phase13_fullset.py` | The verdict of the report over the whole accepted set. `identification_report` compares one fit per candidate form (its S-minimizing constants) with the reference fit of the selected form. For candidate set c in every one-regressor run the script computes the guarded AR statistic of the selected form at its reported (two-step) constants; the diameter of the accepted set, the largest distance of the report (trimmed, and untrimmed) from the reference function to f_s(·; θ) over every candidate s, the selected one included, and every θ with AR_s(θ) at most the critical value; a verdict from these (rejected if the selected form fails its S test; concordant if the reported constants are accepted, no accepted constant is at the bound and the diameter is at most τ = 0.2; discordant otherwise); and the event of the record's guarantee for the report as computed (a candidate has the true form, the report is concordant, and the 10%-trimmed distance from the law to the reference function in the report's scale exceeds 1.027 τ). The accepted constants are explored by sampling as in `phase13_formulaband.py` (normal proposals around the S-minimizer at four scales of the Wald standard errors, then two rounds around the accepted points farthest from the reference function; generator seeded by the run's identity, §3.4), so the diameter is a lower bound. On the 152 runs of the subset of `phase13_reruns.py`, every accepted form with two constants also gets the diameter from a grid of 81 × 81 points over ±8 Wald standard errors (there is no flag for it). No search. `--report` writes the summary, with the verdict at other thresholds (0.05 to 1.0) and the concordant runs whose confidence set holds one form | `phase12/arms.jsonl`; simulated samples | `phase13/fullset.jsonl`; `phase13/fullset.md` | `--workers` (default 2); `--limit`; `--report` |
| `phase13_conditions.py` | Conditions of the theory measured on the one-regressor runs, for candidate set c. `--part conditions`: the eigenvalues, condition number and numerical rank of the pilot weight Ω̂ = A′ diag(r²) A / n; whether the selected formula has a pole or leaves the envelope 3 max\|y\| between sample points (5,000 points, log-spaced over the range of the sample) and whether it exceeds 1,000 max\|y\| at twice or ten times the largest x; and, for the true form, J from the standard starts against J from a start at the true constants, with the same weight. `--part unguarded`: `identification_report` with `envelope_factor = cap_factor = 1e9`, that is with neither the envelope on the constants nor the winsorization inside the weight, next to the guarded report of Phase 12. `--report` writes the summary from whatever parts exist and adds, from `phase12/arms.jsonl`, the headline rates by law and their range with one law left out. No search | `phase12/arms.jsonl`; simulated samples; `phase13/conditions.jsonl`, `unguarded.jsonl` (for `--report`) | `phase13/conditions.jsonl`, `unguarded.jsonl`; `phase13/conditions.md` | `--part conditions` or `unguarded`; `--workers` (default 2); `--limit`; `--report` |
| `phase13_guards.py` | Each guard of the S statistic removed alone. Of the runs that `phase13/unguarded.jsonl` shows concordant with the guards and discordant without them (178), twelve, every 14th in the order (grid, design, law, seed), get three reports: both guards removed, the envelope removed alone, the cap removed alone; for each the verdict, the largest distance between the selected function and a fit in the confidence set, and the number of forms in the set. One process; it overwrites its summary and keeps no records. No search | `phase13/unguarded.jsonl`, `phase12/arms.jsonl`; simulated samples | `phase13/guards.md` (also printed) | none |
| `phase13_union.py` | The candidates of four searches pooled. For each of the 152 runs of `phase13_reruns.py`, the fronts of the four executions (the search of Phase 12 and the three repetitions) are pooled into one candidate set with the templates and scored by `phase12.compute` with the pooled front as the plain front, an empty distilled front and an empty library path, so that the refit, the pilot weight, the criterion and the identification report are those of candidate set c. No search. `--report` compares the outcome of one search (that of Phase 12) with that of the pooled set | `phase12/runs.jsonl` and `phase13/reruns.jsonl` (the fronts); `phase12/arms.jsonl` and `phase13/reruns_arms.jsonl` (for `--report`); simulated samples | `phase13/union.jsonl`; `phase13/union.md` | `--workers` (default 2); `--limit`; `--report` |
| `phase14.py` | The second evaluation, specified in its docstring before any of its data were drawn (README §12.13). `--part laws` writes the five fixed laws outside the class and draws the six smooth ones and the thirty random ones (it stops if `laws.json` exists: the laws are drawn once); `run` makes one plain search for each of the 708 runs (`phase4.run`, no `random_state`) and scores it as candidate set c by `phase12.compute` with an empty distilled front and an empty library path, a search and its scoring interleaved over the workers; `analyse` adds, without a search, the errors on a fresh sample, the error of the derivative, the search's own pick, the templates alone, the penalized sieve (`fit_penalized_sieve` in the script) and the bands of `phase13_band.work` and `phase13_formulaband.work`; `report` writes the summary, whose tables are fixed in the script; `count` prints the size of the design (708: 528 outside the class, 180 new). `--trial` runs every 61st run of the design on a seed that the design does not use and writes to the git-ignored `phase14/trial/`; those runs are not used | `phase14/laws.json`; `phase12/laws.json` (the random laws of Phase 12, not to be drawn again); `phase14/runs.jsonl`, `arms.jsonl` (for `analyse` and `report`), `analysis.jsonl` (for `report`) | `phase14/laws.json`; `phase14/runs.jsonl`, `arms.jsonl`; `phase14/analysis.jsonl`; `phase14/summary.md` | `--part laws`, `run`, `analyse`, `report` or `count`; `--workers` (default 3; `laws` always uses 4); `--limit`; `--trial` |
| `phase14_tables.py` | The two LaTeX tables of the laws of Phase 14, with the constants rounded to three significant digits for display, and, when `phase14/analysis.jsonl` exists, the three tables of its results | `phase14/laws.json`; `phase14/analysis.jsonl` | `paper/sections/second-laws.tex`, `paper/sections/second-newlaws.tex`; `paper/sections/second-results.tex`, `second-secondary.tex`, `second-new.tex` | none |
| `phase15.py` | The third evaluation, specified in its docstring before any of its data were drawn (README §12.14): the report amended with the reduced-form check. `--part laws` writes the four fixed laws outside the class and draws the eight of the family of Phase 14, two for each λ in 0.25, 0.5, 1.0 and 1.5 (it stops with "the laws are written once" if `laws.json` exists); `run` makes one plain search for each of the 512 runs and scores it as candidate set c (`phase14.search_task` and `phase14.score_task`, that is `phase4.run` without a `random_state` and `phase12.compute` with an empty distilled front and an empty library path), a search and its scoring interleaved over the workers; `analyse` adds, without a search, for the selected formula at its selected constants: the verdict of the report and the first-stage F from the scoring, the error of the method and of the cross-validated sieve curve (`symiv.baselines.fit_sieve_iv`) against the law, and `symiv.reduced_form.control_function_deviation` with its defaults (6 spline columns in log x, 6 in the first-stage residual, 8 in the instrument); `report` writes the summary, whose tables are fixed in the script, with the amended verdict at the threshold 0.10 (`THRESHOLD`) and with the Wald test at 5% in its place; `count` prints the size of the design (512: 384 outside the class, 128 on textbook laws). `--trial` runs every 43rd run of the design on a seed that the design does not use and writes to the git-ignored `phase15/trial/`; those runs are not used | `phase15/laws.json`; `phase15/runs.jsonl` (the saved fronts, for `run`), `arms.jsonl` (for `analyse`), `analysis.jsonl` (for `report`); it imports `phase14.py`, which reads `phase14/laws.json` and `phase12/laws.json` | `phase15/laws.json`; `phase15/runs.jsonl`, `arms.jsonl`; `phase15/analysis.jsonl`; `phase15/summary.md` | `--part laws`, `run`, `analyse`, `report` or `count`; `--workers` (default 3); `--limit`; `--trial` |
| `phase15_tables.py` | The two LaTeX tables of Phase 15: the twelve laws outside the class, and the results (the counts of §1, §2 and §4 of `phase15/summary.md`, computed again from the same records with the same threshold) | `phase15/laws.json`, `phase15/analysis.jsonl` | `paper/sections/third-laws.tex`, `paper/sections/third-results.tex` | none |
| `phase15_exploration.py` | The exploration that preceded Phase 15, not a pre-specified analysis: the control-function deviation of the selected formula of candidate set c in every one-regressor run of Phase 12 (688) and every run of Phase 14 (708), from the stored selections and the samples drawn again from the seeds; the summary counts, by group of runs, the concordant runs kept at the thresholds 0.05, 0.10, 0.15 and 0.20 and with the Wald test at 5%, with how many are within 0.1 and 0.2 sd of the law, and the rejections of the Wald test where the form is recovered in Phase 12, by design. The check, its spline dimensions and the threshold 0.10 were chosen on these runs. One pass; it overwrites both files. No search | `phase12/arms.jsonl`, `phase14/arms.jsonl` (with `phase12/laws.json` and `phase14/laws.json`, through the imports); simulated samples | `phase15/exploration.jsonl`; `phase15/exploration.md` | `--workers` (default 3) |
| `phase15_enigh.py` | The reduced-form check on the Engel curves of ENIGH 2022, computed after Phase 15 was read and not pre-specified: for each of the 24 cells (eight shares, three samples), the deviation of the formula selected with the candidates of the method (field `new` of `phase12/apps_enigh.jsonl`) and of the one selected with the larger candidate set (field `old`), with log expenditure as the regressor and log household wages as the instrument, next to the verdict stored for each. The deviation is not clustered by sampling unit. One process; it overwrites both files. No search | `data/enigh2022.csv`; `phase12/apps_enigh.jsonl` | `phase15/enigh_check.json`; `phase15/enigh_check.md` | none |
| `phase16.py` | The fourth evaluation, specified in its docstring before any of its data were drawn (README §12.15): the method, the check and the amended verdict of Phase 15, unchanged, on new samples of the sixteen laws of Phase 15 in four cells (`CELLS`: `strong8`, `het8`, `medium2`, `medium8`), seeds 400 to 405. It has no `--part laws`. `run` makes one plain search for each of the 384 runs and scores it as candidate set c (`phase14.search_task` and `phase14.score_task`), a search and its scoring interleaved over the workers; with a front already in `runs.jsonl` it scores without searching; `analyse` adds, without a search, the rows of `phase15.analyse_task` (the verdict of the report and the first-stage F from the scoring, the error of the method and of the cross-validated sieve curve, and `symiv.reduced_form.control_function_deviation` with its defaults); `report` writes the summary, whose tables are fixed in the script, with the amended verdict at the threshold of Phase 15 (`phase15.THRESHOLD`, 0.10); `count` prints the size of the design (`384 {'out': 288, 'in': 96}` and 96 per cell) and writes nothing. `--trial` runs every 47th run of the design on a seed that the design does not use and writes to the git-ignored `phase16/trial/`; those runs are not used. At the end of `run` and of `analyse` the script stops its worker processes itself and exits (the function `finish`), so it does not wait at the shutdown of the pool as `phase15.py` can (§5.4, step 11) | `phase15/laws.json` (through the import of `phase15.py`, which imports `phase14.py`, which reads `phase14/laws.json` and `phase12/laws.json`); `phase16/runs.jsonl` (the saved fronts, for `run`), `arms.jsonl` (for `analyse`), `analysis.jsonl` (for `report`) | `phase16/runs.jsonl`, `arms.jsonl`; `phase16/analysis.jsonl`; `phase16/summary.md` | `--part run`, `analyse`, `report` or `count`; `--workers` (default 3); `--limit`; `--trial` |
| `phase16_tables.py` | The LaTeX table of the results of Phase 16 (the record supplement's Table S34, `tab:fourth-results`): the counts of §1 and §2 of `phase16/summary.md`, "All" and by cell, computed again from the same records with the same threshold, with the median first-stage F and the number of runs in which the method is closer to the law than the sieve | `phase16/analysis.jsonl` | `paper/sections/fourth-results.tex` | none |
| `phase17.py` | The fifth evaluation, specified in its docstring before any of its data were drawn (README §12.16): the method, the check and the amended verdict of Phase 15, unchanged, on thirty-two new laws outside the class and the four textbook laws in seven cells (`CELLS`: `strong`, `D9`, `D7`, `D8`, `het`, `D2`, `strong8`), seeds 500 to 504. `--part laws` draws the thirty-two laws, eight from each of four families (it stops with "the laws are drawn once" if `laws.json` exists); `run` makes one plain search for each of the 1,420 runs (`phase14.search_task`), a distilled search as well for the 320 runs of `strong` and `D9` on the laws outside the class, and scores each run: with a distilled front by the scoring of Phase 12 (`phase12._safe`, the six candidate sets), without one as candidate set c (`phase14.score_task`); the fitted formula of every candidate is kept (`fitted`). A search and its scoring are interleaved over the workers; with a front already in `runs.jsonl` it scores without searching. `analyse` adds, without a search: the verdict of the report and the first-stage F from the scoring, `symiv.reduced_form.control_function_deviation` with its defaults, and the errors in the sample, on a fresh sample and for the derivative of the method, of the cross-validated sieve (`fit_sieve_iv`), of the penalized sieve (`phase14.fit_penalized_sieve`), of kernel IV (`symiv.baselines.npiv.fit_kiv`), of the control-function spline (`fit_cf_spline` in the script: 8 spline columns in log x, 5 in the first-stage residual) and of the selections of candidate sets b, e and a; the smallest error among the candidates of set c (`oracle`); and, for the runs that the report calls concordant, the verdict over the whole accepted set (`phase13_fullset.work`). `report` writes the summary, whose tables are fixed in the script, with the amended verdict at the threshold 0.10 (`THRESHOLD`); `count` prints the size of the design and writes nothing. `--trial` runs every 97th run of the design on a seed that the design does not use and writes to the git-ignored `phase17/trial/`; those runs are not used. At the end of `run` and of `analyse` the script stops its worker processes itself and exits (the function `finish`), as `phase16.py` does | `phase17/laws.json`; `phase17/runs.jsonl` (the saved fronts, for `run`), `arms.jsonl` (for `analyse` and `report`), `analysis.jsonl` (for `report`); it imports `phase12.py` and `phase14.py`, which read `phase12/laws.json` and `phase14/laws.json`; simulated samples | `phase17/laws.json`; `phase17/runs.jsonl`, `arms.jsonl`; `phase17/analysis.jsonl`; `phase17/summary.md` | `--part laws`, `run`, `analyse`, `report` or `count`; `--workers` (default 3); `--limit`; `--trial` |
| `phase17_size.py` | The size of the test behind the report at the true form, specified in its docstring and committed with the specification of Phase 17 (README §12.16). For each of the four textbook laws in eight designs (`CELLS`: D1, D1 with `het = 0.5`, D2, D5, D7 and D9 at n = 2,000; D1 and D7 at n = 8,000) and each of 500 samples, the constants of the law's own form are fitted by GMM as in the report (`fit_gmm`, bound 10) and the cap is computed from the residuals of that fit as in `identification_report`; then, for four variants (both guards, the cap alone, the envelope alone, neither), the Anderson–Rubin statistic at the true constants (`ar_statistic`) and the S statistic, its minimum over the constants (`s_statistic`). The work is done in 640 blocks of 25 samples, one row per block. `--part report` gives the share of samples in which each statistic exceeds the 95% point of χ²(K), by design and by design and law. No search; it reads no record | none (simulates) | `phase17/size.jsonl`; `phase17/size.md` | `--part run` or `report`; `--workers` (default 2; the original run used 1) |
| `phase17_sensitivity.py` | The output of the method with one tuning constant changed, specified in its docstring and committed with the specification of Phase 17 (README §12.16); no expectation is written down. For the 320 runs of Phase 17 on the laws outside the class in the cells `strong` and `D9`, the saved plain front with the eleven templates is scored again under eight variants: the default (K by the rule of the method, 13 at n = 2,000; w = 0.5; C = 10), K = 7, K = 26, w = 0, w = 0.25, w = 1, C = 5, C = 20. Each variant computes the pilot weight, the refit and score of every candidate, the selection, the identification report and the reduced-form check with the changed constant. `--part report` gives, by variant, the median error, the runs within 0.2 and 0.1 sd, the positive verdicts of the report and of the amended verdict with those within 0.2, and the runs in which the selected function is within 0.1 sd (of the law) of the one selected under the default. No search | `phase17/runs.jsonl` (with `phase17/laws.json`, through the import of `phase17.py`); simulated samples | `phase17/sensitivity.jsonl`; `phase17/sensitivity.md` | `--part run` or `report`; `--workers` (default 3); `--limit` |
| `phase17_enigh.py` | Functionals of the Engel curve of food at home on ENIGH 2022 across the accepted forms; specified in its docstring after the earlier results of the application had been seen, so not pre-specified (README §12.16). Four samples (all 32,007 households of the application, and three household compositions; a fourth composition has fewer than 1,500 households and is dropped), each without weights and with the survey's expansion factor in the moments, the quantiles and the bootstrap. `--part search` makes one plain search per composition (`phase6_engel.searches` settings, `random_state` 0); for all households the saved plain front of `phase10/enigh.json` is used. `--part analyse` runs `phase6_engel.run_one` with the plain front and the templates, clustered by sampling unit, the reduced-form check (unweighted), the formula confidence set with every form at its S minimizer, the functionals (the share at the 25th, 50th and 75th percentiles of expenditure, their difference, the elasticity at the same percentiles, the sign of the second derivative at the median) for the selected formula, the forms of the set, the Working–Leser line, the quadratic and the sieve curve, and a cluster bootstrap of the selected form's constants; it compares its unweighted run on all households with the saved selection of `phase12/apps_enigh.jsonl`. `--part report` writes the summary, with the timings at its end. Resumable: a finished search, analysis or bootstrap is kept unless `--redo` is given | `data/enigh2022.csv`; `phase10/enigh.json` (the saved front of all households); `phase12/apps_enigh.jsonl` (the saved selection and the formula of the larger candidate set); `phase17/enigh_use.json` (for `analyse` and `report`) | `phase17/enigh_use.json`; `phase17/enigh_use.md` | `--part search`, `analyse` or `report`; `--only` (samples); `--boot` (default 200); `--no-boot`; `--redo` |
| `phase17_tables.py` | The LaTeX tables of Phase 17. From `analysis.jsonl`, with the same counts as `phase17/summary.md` (the script checks the primary counts against that file): the results by cell (`tab:fifth-results`), the verdicts against the errors (`tab:fifth-verdicts`), the baselines (`tab:fifth-baselines`) and the outcomes by law (`tab:fifth-bylaw`); from `laws.json`, the thirty-two laws (`tab:fifth-laws`); the tables of `size.md` (`tab:fifth-size`) and of `sensitivity.md` (`tab:fifth-sens`, written only if that file exists) and the rows of the table of the ENIGH functionals from `enigh_use.md` (`tab:enigh-use`), read from those files and set in LaTeX | `phase17/laws.json`, `analysis.jsonl`, `summary.md`, `size.md`, `sensitivity.md`, `enigh_use.md` | `paper/sections/fifth-results.tex`, `fifth-verdicts.tex`, `fifth-baselines.tex`, `fifth-laws.tex`, `fifth-bylaw.tex`, `fifth-size.tex`, `fifth-sens.tex`, `fifth-enigh.tex` | none |
| `phase18.py` | The sixth evaluation, specified in its docstring before any of its data were drawn (README §12.17): the final procedure against its simpler competitors on 32 laws in four cells (`strong`, `D9`, `het`, `strong8`), seeds 600 to 603; the docstring holds the fifteen expectations. `--part laws` draws the twenty laws outside the class and the eight random laws inside it (it stops with "the laws are drawn once" if `laws.json` exists); `count` prints the design and writes nothing (512 samples, 2,560 searches, 5,056 candidate sets); `run` makes the searches of each sample (three squared-error searches `s1`, `s2`, `s3` in every cell; a moment-loss search `m` and the two distilled searches `e` and `f` in `strong` and `het`; `u100` and `unorm` on the rescaled sample in `strong`), saves each front with PySR's own pick, and scores the candidate sets `c1`, `c2`, `c3`, `p3`, `b`, `s1only`, `s3only`, `m`, `e`, `f`, `a` and `o` by the code of Phase 12 (`phase12.compute`), the refit and the S statistic of a candidate being computed once per sample and reused across the sets; with the fronts already in `runs.jsonl` it scores without searching. `analyse` adds, without a search: the six baselines (cross-validated sieve, penalized sieve, kernel IV as coded in Phase 17 at n = 2,000 only, control-function spline, tuned kernel IV, RKHS minimax), the errors of every selection and standalone estimator in the sample, on a fresh sample, for the derivative and over the central 80% of x, the report with and without the guards, the verdict over the whole accepted set, the stability of `c1`, `c2`, `c3`, and the Jacobian diagnostic. `report` writes the summary, whose tables are fixed in the script, with the hybrids `h_pen` and `h_cf` and the intervals over laws. `--trial` runs three samples of seed 900 and writes to `phase18/trial/` (committed; not used). At the end of `run` and of `analyse` the script stops its worker processes itself and exits (`finish`), as `phase16.py` does | `phase18/laws.json`; `phase18/runs.jsonl` (the saved fronts, for `run`), `arms.jsonl` (for `analyse` and `report`), `analysis.jsonl` (for `report`); it imports `phase12.py`, `phase14.py` and `phase17.py`, which read their `laws.json`; simulated samples | `phase18/laws.json`; `phase18/runs.jsonl`, `arms.jsonl`; `phase18/analysis.jsonl`; `phase18/summary.md` | `--part laws`, `count`, `run`, `analyse` or `report`; `--workers` (default 3); `--limit` (samples); `--trial` |
| `phase18_expectations.py` | The fifteen expectations of Phase 18 scored from the records, each as it is worded, with every reading of a wording that admits more than one and the verdict "not decidable" where the readings disagree (README §12.17). `--part stable` recomputes the reduced-form check of the selections of `p3`, `c1`, `c2` and `c3` on every sample with `symiv.reduced_form_stable` (resumable, one process). `--part report` writes the scoring, the same scoring with the stable check, a comparison of 159 numbers with `summary.md`, and a section of things a reader should know. No search | `phase18/analysis.jsonl`, `arms.jsonl`, `runs.jsonl`, `summary.md`; `phase18/stable_check.jsonl` (for `report`); the git history (for the commit of the specification); simulated samples | `phase18/stable_check.jsonl`; `phase18/expectations.md` | `--part stable` or `report`; `--limit` |
| `phase18_byseed.py` | The three primary outcomes of Phase 18 for each of its four seeds, and a count of the distinct draws of the instrument, the regressor and the structural error in each of the six evaluations (the designs draw them from the seed alone, so the laws of a seed share them; §8). One pass; it overwrites its file. No search | `phase18/analysis.jsonl`; `arms.jsonl` of Phases 12 and 14 to 18; simulated samples | `phase18/byseed.md` | none |
| `phase18_baselines_trial.py` | The trial on which the settings of the baselines of Phase 18 were fixed: 323 fits of the baselines on trial seeds (910 and above), with their errors and times. It is not a result and not part of the chain; its docstring gives 15 minutes | simulated samples | `phase18/trial/baselines.jsonl`, `baselines.md` | `--part count`, `run` or `report`; `--workers` (default 2); `--limit` |
| `phase19_common.py` | Shared by the three scripts of Phase 19: the audit subset (the runs of Phase 17 in the cells `strong`, `het` and `D8`, seeds 500 and 501, the 36 laws, the first search: 216 runs), the report of a run rebuilt from its record (`prepare`), the larger searches over the constants (`audit_J`, `audit_S`: Latin hypercube starts and differential evolution), and the quantile of a weighted sum of chi-squares (Imhof's method, with a simulated fallback). Not run by itself | `phase17/arms.jsonl`, `analysis.jsonl` | | |
| `phase19_audit.py` | The optimization audit (README §12.18): for every candidate of set c in the 216 runs, the J of the selection and the S statistic of the report minimized again with the larger search, and the report formed again from the lower minima; the summary counts the forms whose S falls by more than 0.1, the forms that enter or leave the set, the verdicts and the selections that change, and the accuracy of the positive verdicts before and after. `--part count` prints the subset (216 runs, 4,308 candidates). No search | `phase17/arms.jsonl`, `analysis.jsonl` (with `--trial`, the git-ignored `phase17/trial/`); simulated samples | `phase19/audit.jsonl`; `phase19/audit.md` | `--part count`, `run` or `report`; `--workers` (default 3); `--limit`; `--trial` |
| `phase19_stat.py` | Three statistics for inclusion in the set of the report: the conventional Anderson–Rubin statistic, the guarded statistic that the report uses, and the guarded statistic with a critical value calibrated to its weight (README §12.18). `--part sets` (Part 1, not pre-specified) forms the report of the 216 runs under each, the selection unchanged. `--part size` (Part 2, specified in the docstring before its samples were drawn) simulates the four textbook laws in five designs (D1, `het`, D2, D7, `t3`) at n = 2,000 with K = 7, 13 and 26 (200 samples) and at n = 8,000 with K = 13 and 20 (40 samples), and records the rejection of the true form at the true constants and at the minimum, and, on the first 10 and 2 samples, of alternatives (power); the work is done in 960 blocks of 5 samples. `--part report` writes both parts. No search | `phase17/arms.jsonl`, `analysis.jsonl` (Part 1); none for Part 2 (simulates) | `phase19/stat_sets.jsonl`, `stat_size.jsonl`; `phase19/stat.md` | `--part sets`, `size` or `report`; `--workers` (default 3); `--limit`; `--n 2000` or `8000`; `--trial` |
| `phase19_fullset.py` | Three levels of the positive verdict on the 216 runs (README §12.18): the report as computed (one fit per form), every accepted constant of every form of the set (functions), and the functions with the constants; the range of each functional over the accepted constants comes from `symiv.envelope` and is an inner value. No search | `phase17/arms.jsonl`, `analysis.jsonl`; simulated samples | `phase19/fullset.jsonl`; `phase19/fullset.md` | `--part run` or `report`; `--workers` (default 3); `--limit`; `--trial`; `--no-functionals` |
| `phase20_common.py` | Shared by the scripts of Phase 20: the ENIGH food-at-home sample of the application (through `phase10_enigh.py`), the records keyed by `unit`, the resumable loop. Not run by itself | `data/enigh2022.csv` | | |
| `phase20_weighted.py` | The food-at-home curve with the survey weights used in every step (README §12.19; not pre-specified). `--part search` makes one weighted search (`phase4.SEARCH`, `random_state` 0). `--part run` computes the four cells (search unweighted or weighted × tests unweighted or weighted: `UU`, `UW`, `WU`, `WW`) with the weighted reduced-form check, and bootstraps of the functionals over primary sampling units and stratified; without `--only` it bootstraps every cell (eight bootstraps), and the committed records hold those of the cell `UW` only, made with `--only analyse boot:UW` | `data/enigh2022.csv`; `phase17/enigh_use.json` (the saved fronts and the unweighted run); `phase20/weighted_front.json` | `phase20/weighted_front.json`; `phase20/weighted.jsonl`; `phase20/weighted.md` | `--part search`, `run` or `report`; `--workers`; `--only`; `--boot` (default 200); `--limit` |
| `phase20_stability.py` | The search repeated five times on the survey sample, and the pooled protocol applied (README §12.19; not pre-specified). `--part search` makes five searches without a `random_state`, one after another. `--part run` analyses each front with the templates as the application does, analyses the five fronts pooled with the templates (`analyse:pooled`), and compares the selections, the sets and the functionals (`compare`) | `data/enigh2022.csv`; `phase20/stability_fronts.json` | `phase20/stability_fronts.json`; `phase20/stability.jsonl`; `phase20/stability.md` | `--part search`, `run` or `report`; `--workers`; `--only`; `--limit` |
| `phase20_exclusion.py` | Sensitivity of the food-at-home curve to a bounded violation of the exclusion restriction (README §12.19; not pre-specified): the outcome is shifted by γ times a function of the instrument, linear or squared, for γ in 0, ±0.25, ±0.5, ±1 and ±2 (17 units), and the selection, the report, the check and the functionals are computed again from the saved fronts. `--part quad` repeats a unit with the quadratic form added to the candidates; without `--only` it does all 17, and the committed records hold four, made with `--only lin:-1 lin:-2 sq:+1 sq:+2`. No search | `data/enigh2022.csv`; `phase17/enigh_use.json` (the saved fronts) | `phase20/exclusion.jsonl`, `exclusion_quad.jsonl`; `phase20/exclusion.md` | `--part run`, `quad` or `report`; `--workers`; `--only`; `--limit` |
| `phase20_uncertainty.py` | Uncertainty of the share and of the elasticity of food at home at median expenditure (README §12.19; not pre-specified): a cluster bootstrap of the alternative estimates (`alt`), the range of each functional over the accepted constants of the forms of the set of each cell (`env`) and of each of the eight forms of the pooled set of five searches (`envp`), and the sieve with its dimension chosen by J in each bootstrap sample (`sievej`), for four samples and two weightings. No search | `data/enigh2022.csv`; `phase17/enigh_use.json`; `phase20/stability.jsonl` (the pooled set, for `envp`) | `phase20/uncertainty.jsonl`; `phase20/uncertainty.md` | `--part run` or `report`; `--workers`; `--only`; `--boot` (default 200); `--limit` |
| `phase20_rank.py` | The rank safeguard applied to what had been run (README §12.19; not pre-specified): the Angrist–Krueger report within and across years of birth, the demonstration of `phase5_discrete.py` (four units), and the 60 saved runs of design D4, whose instrument takes four values; each unit gets the ranks, the effective number of parameters and the verdict with the safeguard ("not testable" where the test has no degrees of freedom). No search | `data/ak91.dta`; `phase12/ak_method.json`; `phase4/analysis.jsonl`, `phase5/identification.jsonl`; simulated samples | `phase20/rank.jsonl`; `phase20/rank.md` | `--part run` or `report`; `--workers`; `--only`; `--limit` |
| `phase20_oj.py` | The orange-juice demand curves with covariances of the moments that allow dependence across weeks (README §12.19; not pre-specified): for 11 products and 2 sets of controls, the tests with the store-weeks independent, clustered by week, and with HAC covariances of 4, 8 and 13 weeks, with a moving-block bootstrap (110 units). `--part audit` recomputes the S statistics of 20 units with more starts. The report's section on the domain reads `domain.jsonl`. No search | `data/orangejuice_yx.csv`; `phase11/oj.jsonl`, `phase12/apps_oj.jsonl`; `phase20/domain.jsonl` (for `report`) | `phase20/oj.jsonl`, `oj_audit.jsonl`; `phase20/oj.md` | `--part run`, `audit` or `report`; `--workers`; `--brands`; `--specs`; `--cov`; `--limit` |
| `phase20_domain.py` | The domain of every formula reported in an application (README §12.19; not pre-specified): whether it is defined, finite and differentiable on the range of the data and what it does beyond it; 420 formulas with the committed records. It reads the records of the other scripts of Phase 20 when they exist, so it runs after them; the file is rewritten each time. No search | the data files; `phase12/apps_*.jsonl`, `ak_method.json`; `phase17/enigh_use.json`; `phase20/exclusion.jsonl`, `weighted.jsonl`, `stability.jsonl`, `oj.jsonl` when present | `phase20/domain.jsonl`; `phase20/domain.md` | `--part run` or `report` |
| `phase20_figure.py` | Figure S6 of the record supplement: the food-at-home Engel curve on ENIGH 2022 with the forms of the pooled set and the alternative estimates on a common scale. `--part report` lists what is drawn | `data/enigh2022.csv`; `phase17/enigh_use.json`; `phase20/stability.jsonl`, `weighted.jsonl` | `paper/figures/enigh_food_forms.pdf`; `phase20/enigh_food_forms.png`, `figure.json`; `phase20/figure.md` | `--part figure` or `report` |
| `phase21_reanalysis.py` | A re-analysis of the records of Phases 12 and 14 to 17 (README §12.20; not pre-specified), 3,552 runs. `--part metrics` computes, for the selection of the method and of the templates alone, the errors in the sample and on a fresh sample, the distance between the two and the reduced-form check. `--part tplreport` computes the identification report with the templates as the only candidates. `--part report` writes the summary (the templates alone against the search, the verdict by law, the withheld verdicts as a reject option, the fallback rule to a nonparametric estimate) and the table by law, with intervals from 2,000 resamples of the laws. `--part verify` recomputes the report of set c for a few runs against the records. `--part check` asserts the headline counts of the record on the committed records (505 of 688 and the others listed in the script): after a rerun of the searches those counts differ and the step stops with an assertion error, so it belongs to the check of §5.5 and not to the chain. No search | `arms.jsonl` and `analysis.jsonl` of Phases 12 and 14 to 17; `phase15/exploration.jsonl`; simulated samples | `phase21/metrics.jsonl`, `tplreport.jsonl`; `phase21/summary.md`, `bylaw.md` | `--part check`, `metrics`, `tplreport`, `verify` or `report`; `--workers` (default 3); `--limit`; `--evals`; `--trial` |
| `phase21_chronology.py` | What each of the five evaluations fixed in advance and when: the commits of the specifications and of the records from the git history, the first and last lines of the run logs, and a classification of the numbers quoted in the abstract and in the introduction as pre-specified or not. It reads the logs at the repository root (`logs/phaseNN_run.log`, git-ignored) and prints "log not found" for a log that is absent, which is the case after the chain of §5.4, whose logs go elsewhere | the git history; `logs/phase*_run.log` | `phase21/chronology.md` | none |
| `phase22_stable.py` | The reduced-form check recomputed with the stable version on every saved selection that reports it (README §12.21; not pre-specified): eleven groups, 9,911 computations (Phases 15, 16 and 17, the exploration of Phase 15, the sensitivity study of Phase 17, the templates alone of Phase 21, and the Engel-curve analyses of Phases 15, 17 and 20). Each row has the saved deviation, the deviation as coded now and the stable one; the report counts the amended verdicts that change and gives the headline counts both ways. One process; a run stops after `--budget` seconds (default 480) and is launched again, or is given a larger budget. `--part count` prints the groups. No search; it modifies no record | the records of Phases 15, 16 and 17 (`arms.jsonl`, `analysis.jsonl`, `exploration.jsonl`, `sensitivity.jsonl`, `enigh_check.json`, `enigh_use.json`), of Phase 20 (`weighted.jsonl`, `exclusion.jsonl`, `stability.jsonl`) and of Phase 21 (`metrics.jsonl`, `tplreport.jsonl`); `phase22_checks/defect_a_rows_v2.jsonl` (for the report); `data/enigh2022.csv`; simulated samples | `phase22_checks/stable.jsonl`; `phase22_checks/stable.md` | `--part run`, `report` or `count`; `--limit`; `--budget`; `--groups` |
| `phase22_checks/defect_a_cf_deviation.py`, `defect_a_report.py` | The examination of the first defect reported in review: the nuisance matrix of `control_function_deviation` holds rounding-error directions of the finite-difference gradient. `--part run` recomputes the deviation of the 1,420 runs of Phase 17 under several variants of the projection (resumable, budget 480 s); `--part report` and `defect_a_report.py` print a summary (the committed `defect_a_report.txt` is that print-out); `--part synthetic` runs constructed cases | `phase17/analysis.jsonl`; simulated samples | `phase22_checks/defect_a_rows_v2.jsonl` | `--part run`, `report` or `synthetic`; `--budget` |
| `phase22_checks/defect_b_ar_pinv.py` | The examination of the second reported defect: the exception branch of `symiv.identification.ar_statistic` calls a pseudo-inverse. `--part repro` is a minimal reproduction, `records` checks the saved records for non-finite statistics, and `p13`, `size` and `p17` recompute 22 unguarded reports of Phase 13, 32 blocks of the size study of Phase 17 and unguarded reports of runs of Phase 17 (16 rows within the budget). In none of the recomputed cases was the branch reached with a non-finite matrix, and `identification.py` was left unchanged | `phase13/unguarded.jsonl`, `phase17/size.jsonl`, `phase17/arms.jsonl`; simulated samples | `phase22_checks/defect_b_p13.jsonl`, `defect_b_size.jsonl`, `defect_b_p17.jsonl` | `--part repro`, `records`, `p13`, `size` or `p17`; `--budget` (default 420); `--start`; `--stride` |
| `phase24.py` | The replication of the sixth evaluation with independent draws, specified in its docstring before any of its data were drawn (README §12.22): the 32 laws of Phase 18 in three cells (`strong`, `D9`, `het`, all at n = 2,000), seed indices 700 to 711, each sample drawn from a seed derived from its labels; the docstring holds the six expectations, and the function `score` of the script, committed with it, evaluates them. `--part count` prints the design and writes nothing (1,152 samples, 3,456 searches, 5,040 candidate sets, 5,760 derived seeds); `check` draws the 1,152 samples and their fresh samples and verifies that the derived seeds are distinct and that no two samples share an array (it stops with "THE CHECK OF THE DRAWS FAILED" otherwise); `run` makes the three squared-error searches `s1`, `s2`, `s3` of each sample (`phase18.search_task`, with the derived `random_state`), saves each front with PySR's own pick, and scores the candidate sets `p3`, `c1`, `b`, `s3only` and, on the laws inside the class, `o` by `phase18.score_task`; with the fronts already in `runs.jsonl` it scores without searching. `analyse` adds, without a search: the five baselines of `phase18.baseline_fits` (cross-validated sieve, penalized sieve, tuned kernel IV, RKHS minimax, control-function spline), the errors of every selection and standalone estimator in the sample, on a fresh sample, for the derivative and over the central 80% of x, the elasticity at the three quartiles of x (`symiv.elasticity`), and the reduced-form check with the stable version beside the one as coded. `report` writes the summary, whose tables are fixed in the script, with the hybrids `h_pen`, `h_cf`, `h_pen_st` and `h_cf_st`; `expectations` writes the scoring of the six expectations; `known` applies the same scoring to the records of Phase 18, on its three cells at n = 2,000 and on its four, and prints the numbers that the docstring quotes as known in advance. `--trial` runs three samples on seed indices of 1,990,000 and above and writes to `phase24/trial/` (committed; not used). At the end of `run` and of `analyse` the script stops its worker processes itself and exits, as `phase18.py` does | `phase18/laws.json` (and, through the imports of `phase18.py`, the `laws.json` of Phases 12, 14 and 17); `phase24/runs.jsonl` (the saved fronts, for `run`), `arms.jsonl` (for `analyse` and `report`), `analysis.jsonl` (for `report` and `expectations`); for `known`, `phase18/analysis.jsonl` and `stable_check.jsonl`; simulated samples | `phase24/draws_check.md`; `phase24/runs.jsonl`, `arms.jsonl`; `phase24/analysis.jsonl`; `phase24/summary.md`; `phase24/expectations.md` | `--part count`, `check`, `run`, `analyse`, `report`, `expectations` or `known`; `--workers` (default 2); `--limit` (samples); `--trial` |
| `phase25_common.py`, `phase25_trial.py`, `phase25_pensieve.py`, `phase25_generation.py` (with `phase25_generation_run.cmd`), `phase25_selection.py` | Development trials for several regressors on trial seed indices of 1,990,000 and above, not specified in advance and not evidence (README §11). `phase25_common.py` holds the shared code (the laws, the searches, the sets of candidates; it sets 2 Julia threads per process and one BLAS thread before NumPy loads, and Phases 26 to 28 import it); `phase25_trial.py` runs the procedure and the baselines at d = 1, 2, 3 and small n by jobs (`grid`, `grid2`, `het`, `size`, `iters`) and times each component; `phase25_pensieve.py` compares penalized and cross-validated sieves; `phase25_generation.py` scores generators of candidates by whether they contain the true form (`laws`, `contain`, `count`, `run`, `report`; it stops submitting units after `--minutes`); `phase25_selection.py` applies selection rules to the pooled candidates of the generation study | simulated samples; `phase25/trial/random_laws.json` and `generation.jsonl` (for the selection study) | `phase25/trial/`: `samples.jsonl` and `summary.md`; `pensieve.jsonl`, `pensieve.md`; `random_laws.json`, `contain.json`, `generation.jsonl`, `generation.md`, `gen_cache/`; `selection.jsonl`, `selection.md`; the logs of each | `--part`; `--job`; `--workers`; `--minutes`; `--limit` |
| `phase26.py` | The evaluation over the number of regressors and the sample size, specified in its docstring before its first sample (README §12.23): eight expectations, coded in the functions `E1` to `E8`. `--part laws` draws the 27 laws once (it refuses when `laws.json` exists); `count` prints the design and writes nothing; `check` draws every sample and fresh sample and verifies that the seeds are distinct and that no two samples share an array (it exits with an error otherwise); `run` computes, for each sample, the first step, the library, the three searches on the first step (and at n = 1,000 the three on y of the arm O), the refit of every candidate, the selections of P, T, LT, ST, O and the oracle, and the report and check; each search front is saved in `search_cache/` as it ends and read from there by a later run, and a sample whose run raises gets one more try in the same pass (its failed attempts stay in `runs.jsonl` with an `error` field, which the analysis ignores); `analyse` computes, without a search, the baselines and the errors of every selection and baseline; `report`, `figures` and `expectations` read the records. At the end of `run` and of `analyse` the script stops its worker processes itself and exits | `phase26/laws.json`; for `laws`, `phase18/laws.json` and `phase25/trial/random_laws.json`; `phase26/search_cache/`; `runs.jsonl` (for `analyse`), `analysis.jsonl` (for `report`, `figures`, `expectations`); simulated samples | `phase26/laws.json`; `draws_check.md`; `search_cache/*.jsonl`; `runs.jsonl`; `analysis.jsonl`; `summary.md`; `figures/*.pdf`; `expectations.md` | `--part laws`, `count`, `check`, `run`, `analyse`, `report`, `figures` or `expectations`; `--workers` (default 2); `--limit` (samples); `--trial` (seed index 1,990,500, to `phase26/trial/`) |
| `phase27.py` | The evaluation over the strength of the instruments at d = 2 and n = 1,000, specified in its docstring before any search or estimate on its samples (README §12.24): six expectations, coded in the functions `W1` to `W6`. It imports `phase26.py` and, when it is the main program or one of its workers, replaces the functions that define the samples, their seeds and the cache (`configure`), so `run` and `analyse` are those of Phase 26; the parts are those of Phase 26 without `laws`, and the report and the figures add the cell of Phase 26 at d = 2, n = 1,000 as the point π = 1 | `phase26/laws.json` (the laws of d = 2); `phase26/analysis.jsonl` (the point π = 1, for `report` and `figures`); its own `search_cache/`, `runs.jsonl`, `analysis.jsonl`; simulated samples | `phase27/draws_check.md`; `search_cache/*.jsonl`; `runs.jsonl`; `analysis.jsonl`; `summary.md`; `figures/*.pdf`; `expectations.md` | `--part count`, `check`, `run`, `analyse`, `report`, `figures` or `expectations`; `--workers` (default 2); `--limit`; `--trial` (to `phase27/trial/`) |
| `phase26_tables.py` | Writes the record's tables of Phases 26 and 27 from their analysis records (medians by cell, the paired counts "P closer than b", the verdicts, the curve over instrument strength), so that no number is copied by hand | `phase26/analysis.jsonl`, `phase27/analysis.jsonl` (with `--trial`, those of `trial/`) | `paper/tables/curves_listed.tex`, `curves_offlist.tex`, `curves_verdict.tex`, `supp_curves_{error,deriv,elast_rms}_{A,B,C}.tex`, `curve_pi.tex` (with `--trial`, to `paper/tables/trial/`, not evidence) | `--trial` |
| `phase36_arms_table.py` | Writes the record's Table 2, the arms of the first evaluation on listed laws (P, LT, T, the control-function spline and the oracle: medians by cell, the samples in which LT is closer than P and than the spline, the true form selected), and prints the pooled counts that the text of the record cites; nothing is refitted | `phase26/analysis.jsonl` | `paper/tables/curves_arms.tex` | none |
| `phase28_enigh2.py` | The Engel curves with two regressors on ENIGH 2022, specified in its docstring before the run on the whole sample (README §12.25). `--part count` prints the design and writes nothing; `run` computes, for each share on all households and on each half of the sampling units, the pilot weight, the first step with a residual spline for expenditure only (`symiv.baselines.multi_exog`), the library and the three searches of `phase26.py` at d = 2, the refits and the selections of P, T, LT and ST, and on all households the identification report, the forms not rejected (each at its S minimizer) and the reduced-form check (recorded only); each front is saved in `search_cache/` and read from there by a later run; `analyse` computes, without a search, the baselines, the functionals at the median household and over the interior, their range over the forms not rejected with a count of distinct functions, and the hold-out (each estimator fitted on one half and tested on the other by the Anderson–Rubin statistic, clustered); `report` writes the summary | `data/enigh2022.csv` through `phase10_enigh.load`; `phase28/search_cache/`; `runs.jsonl` (for `analyse`), `analysis.jsonl` (for `report`) | `phase28/search_cache/*.jsonl`; `runs.jsonl`; `analysis.jsonl`; `summary.md` (with `--out DIR`, the same files in that folder) | `--part count`, `run`, `analyse` or `report`; `--workers` (default 1); `--shares`; `--rows N` (a seeded subsample, with `--out`; the smoke tests) |
| `phase28_tables.py` | Writes the record's tables of Phase 28 from its records; it selects and formats quantities that `summary.md` reports and computes nothing new | `phase28/runs.jsonl`, `analysis.jsonl` | `paper/tables/enigh2_main.tex`, `supp_enigh2_P.tex`, `supp_enigh2_food.tex`, `supp_enigh2_elasticity.tex`, `supp_enigh2_d_logsize.tex`, `supp_enigh2_holdout.tex` | none |
| `phase28_figure.py` | Not fixed in advance: draws, for food at home, the expenditure elasticity and the effect of household size against per-capita expenditure (between its 5th and 95th percentiles) at household sizes 2, 4 and 6, for every distinct function among the forms not rejected, the selected formula and the selection of the arm T; it reads only the records and evaluates their formulas on a grid | `phase28/runs.jsonl`, `analysis.jsonl` | `paper/figures/enigh2_food.pdf`, `phase28/enigh2_food.png`, `phase28/figure.json` (the spread of the forms at the 5th percentile, the median and the 95th percentile) | none |
| `phase29_candidates.py` | Not specified in advance: every candidate of P in the finished runs of Phases 26 and 27 with its errors against the law (README §12.26). It runs no search, draws no new sample and changes no record of those phases. `--part records` writes, for each sample, the candidates of P as the run record holds them (the formula as proposed and at its refitted constants, source, nodes, constants, J, score, whether it has the true form) with, computed on the regenerated sample, the function, fresh-sample, derivative and elasticity errors of each and its distance from the control-function first step (`dist_cf`) and from the sieve (`dist_sieve`), the errors of the first step, of the sieve and of the oracle, and four checks whose conjunction is `reproduced` (the seed text; the selection recomputed from the scores against the recorded one; its error and the error of the first step against the analysis record). It is resumable: a sample with a record is skipped. `--part verify` refits every candidate of a spread of samples from the saved fronts with `symiv.fit_p` and compares it with the run record. `--part S` (optional, about 50 worker-hours, not run beyond a test) recomputes the identification report with the S statistic of every candidate. `records_task` is also called by `phase30.py`, and through it by `phase31.py` | `phase26/runs.jsonl`, `analysis.jsonl`, `laws.json`; `phase27/runs.jsonl`, `analysis.jsonl`; for `verify`, their `search_cache/`; simulated samples | `phase29/candidates.jsonl` (committed as `candidates.jsonl.gz`); `verify.jsonl`; `reports.jsonl` | `--part`, `--workers`, `--limit`, `--spread`, `--phase` |
| `phase29_rules.py` | Exploratory, on used samples: applies to the candidate records a selection that adds λ ln(n) dist_cf² to the criterion (λ = 25 and 50), a verdict that is positive when the J test does not reject and dist_cf ≤ 0.1, and the estimate that reports the spline where the verdict is not positive, and prints by group, d, n and instrument strength the positive verdicts and those within 0.2, the errors, and the new selection against the original one (a difference below 1e-6 is a tie). It reads the plain record file if it exists and the gzip copy otherwise (README §12.26) | `phase29/candidates.jsonl` or `candidates.jsonl.gz` | none (standard output) | none |
| `phase30.py` | The test of the distance rule on new samples, specified in its docstring before any sample of its design was drawn (README §12.27): seven expectations, coded in the functions `C1` to `C7`. It imports `phase26.py`, `phase27.py` and `phase29_candidates.py` and, when it is the main program or one of its workers, replaces the functions of the Phase 26 module that define the samples, their seeds and the cache (`configure`). `--part count` prints the design and compares its seeds with those of Phases 26 and 27 without drawing; `exploratory` writes the tables and the expectation functions on the samples the rule was chosen on (the homoskedastic cells of Phase 26 with n = 500, 1,000, 2,000 and Phase 27 at π = 0.4 and 0.6; not evidence); `check` draws every sample and fresh sample, and those of Phases 26 and 27, and exits with an error if two seeds coincide or two samples share an array; `run` does, for each sample without a candidate record, the run of Phase 26 (`run_task`: first step, library, three searches, refits, selection, report; each front saved in `search_cache/` and read from there by a later run), its analysis (`analyse_task`) and the candidate record of Phase 29 (`records_task`), in one worker, and a sample that fails gets one more try in the same pass; `analysis` computes S2, V2 and R2 from the candidate records with `symiv.selection2`, and writes the tables and the scoring of the expectations | `phase26/laws.json`; for `exploratory`, `phase29/candidates.jsonl` (the plain file: restore it with `gzip -dk` or `--part records`); its own `search_cache/`, `runs.jsonl`, `analysis.jsonl`, `candidates.jsonl`; simulated samples | `phase30/draws_check.md`; `search_cache/*.jsonl`; `runs.jsonl`; `analysis.jsonl`; `candidates.jsonl`; `summary.md`; `expectations.md`; `exploratory.md` (with `--trial`, under `phase30/trial/`) | `--part`, `--workers`, `--limit`, `--trial` |
| `phase31.py` | The test of the distance rule on new samples of the heteroskedastic cell, specified in its docstring before any sample of its design was drawn (README §12.28): five expectations, coded in the functions `H1` to `H5`, of which H3 is an expected failure of the rule. It imports `phase30.py` (and through it `phase26.py`, `phase27.py` and `phase29_candidates.py`) and, when it is the main program or one of its workers, replaces the functions of the Phase 26 module that define the samples, their seeds and the cache, and in the Phase 30 module the list of samples and the label of the records (`configure`). `--part count` prints the design and compares its seeds with those of Phases 26, 27 and 30 without drawing; `exploratory` writes the tables and the expectation functions on the 324 heteroskedastic samples of Phase 26 (used samples; not evidence); `check` draws every sample and fresh sample, and those of Phases 26, 27 and 30, and exits with an error if two seeds coincide, two samples share an array or the errors are not heteroskedastic as the cell says; `run` is the loop of Phase 30 (`run_all`: for each sample without a candidate record the run of Phase 26, its analysis and the candidate record of Phase 29, in one worker, each front saved in `search_cache/`); `analysis` computes S2, V2 and R2 from the candidate records with the function of Phase 30 (`evaluate`), and writes the tables of Phase 30 by group and d, the verdict of P on the same samples and the scoring of the expectations | `phase26/laws.json`; for `exploratory`, `phase29/candidates.jsonl` (the plain file: restore it with `gzip -dk` or `--part records`); its own `search_cache/`, `runs.jsonl`, `analysis.jsonl`, `candidates.jsonl`; simulated samples | `phase31/draws_check.md`; `search_cache/*.jsonl`; `runs.jsonl`; `analysis.jsonl`; `candidates.jsonl`; `summary.md`; `expectations.md`; `exploratory.md` (with `--trial`, under `phase31/trial/`) | `--part`, `--workers`, `--limit`, `--trial` |
| `phase32_enigh2_distance.py` | Post hoc, not specified in advance: the distance rule on the saved candidates of the Engel curves with two regressors (README §12.29). It runs no search, refits no candidate set and edits no file of the earlier phases; it imports `phase28_enigh2.py`, `phase26.py` and `phase29_candidates.py`. `--part records` writes one line for each of the 24 runs of Phase 28: the sample and the clustered criterion of the run, the first step refitted from the work seed, the distance of every candidate from it (`phase29_candidates.dist`), `select_original`, `select2` and `verdict2` of `symiv.selection2` with the J, constants, nodes and score of the run record, the functionals of the formula P selected, of the formula the rule selects and of the spline at the median point of the whole sample and over the interior, and for a half the Anderson–Rubin statistic of the three on the other half; with the checks `cf_info_ok`, `selected_ok`, `refit_ok`, `refit2_ok`, `functionals_ok` and `holdout_ok` against the records of Phase 28. It is resumable: a run with a record is skipped. `--part report` writes the summary from the records only | `phase28/runs.jsonl`, `phase28/analysis.jsonl`; `data/enigh2022.csv` | `phase32/records.jsonl`; `phase32/summary.md` | `--part`, `--shares`, `--samples` |
| `phase33_explore.py` | Exploratory, not specified in advance, on used samples; nothing it writes is evidence (README §12.30). It runs no search and edits no file of the earlier phases; it imports `phase26.py` and `phase25_common.py`. `--part diag` draws again, from its seed, each of the 3,384 samples that have a candidate record in Phases 29, 30 and 31, refits the first step and the sieve with the work seed of the record and checks them against it (`sd_ok`, `err_ok`, `beta_ok`), and writes diagnostics that do not use the law (the distance between spline and sieve, the robust J of each as a function, the LM test of the products v_j z_k in the control-function regression, its robust form, Koenker's test) and three further nonparametric estimates with their errors and every candidate's distance from each (x1: the control-function regression with the products v_j z_k among its controls; x2: also with v_j (z_k² − 1); the mean of spline and sieve); `--part lm2` adds the statistic LM2 of each sample; `--part nonpar` draws 756 exploratory samples of its own at n = 1,000 under seven forms of the error and fits the first step, the sieve and the two extended control functions (no formula); `--part rules` splits the samples by the parity of the seed index, chooses the constants of each of 21 rules on the even half, scores them on the odd half against three requirements, and writes every rule tried, with the grid of each, the diagnostics, five candidate rules at fixed constants (Q1 to Q4) and the table of the exploratory draws. The first three parts are resumable: a sample with a record is skipped | `phase26/laws.json`; `phase29/candidates.jsonl` (or its gzip copy), `phase30/candidates.jsonl`, `phase31/candidates.jsonl`; for `rules`, its own `diag.jsonl`, `lm2.jsonl` and `nonpar.jsonl`; simulated samples | `phase33/diag.jsonl`; `lm2.jsonl`; `nonpar.jsonl`; `exploratory.md` | `--part`, `--workers`, `--limit` |
| `phase34.py` | The test, on new samples, of the extended control function reported behind the test LM2 (R3 of `symiv.extcf`), specified in its docstring before any sample of its design was drawn (README §12.31): thirteen expectations, coded in the functions `N1` to `N6` and `F1` to `F7`, of which F6 is a stated shortfall of the rule and F5 is about the recorded variant Q4. It imports `phase31.py` (and through it `phase30.py`, `phase26.py`, `phase27.py` and `phase29_candidates.py`) and `phase33_explore.py` (its constants and the readers of its records, for `count`, `check` and `exploratory` only) and, when it is the main program or one of its workers, replaces the functions of the Phase 26 module that define the samples, their seeds and the cache, and in the Phase 30 module the list of samples and `sample_task` (`configure`). `--part count` prints the design and compares its seeds with those of Phases 26, 27, 30 and 31 and of the exploratory draws of Phase 33 without drawing; `exploratory` draws 810 samples of its own (first step only) and writes the tables and the expectation functions on them and on the used candidate records of Phases 26, 30 and 31 at n = 1,000 (not evidence); `check` draws every sample and fresh sample, and those of the earlier phases, and exits with an error if two seeds coincide, two samples share an array or the error of a form is not what the form says; `runN` is Part N (`n_task`: for each of the 3,240 samples the draw, `extcf.fit_extended` and the errors of the spline and of x2; no formula and no search); `run` is Part F, the loop of Phase 30 (`run_all`: for each of the 648 samples without a candidate record the run of Phase 26, its analysis and the candidate record of Phase 29, in one worker, each front saved in `search_cache/`), after which `ext_record` draws the sample again, refits the first step from the recorded work seed and checks it against the record (`cf_ok`), and adds LM2, x2 with its errors and every candidate's distance from x2 to the candidate record as `ext`; `analysis` computes S2, V2, R2, R3 and Q4 from the records, and writes the tables of both parts, the tables of Phase 31 by cell and the scoring of the expectations | `phase26/laws.json`; for `exploratory`, `phase29/candidates.jsonl` (or its gzip copy), `phase30/candidates.jsonl`, `phase31/candidates.jsonl`, `phase33/diag.jsonl` and `phase33/lm2.jsonl`; its own `search_cache/`, `partN.jsonl`, `runs.jsonl`, `analysis.jsonl`, `candidates.jsonl`; simulated samples | `phase34/draws_check.md`; `partN.jsonl`; `search_cache/*.jsonl`; `runs.jsonl`; `analysis.jsonl`; `candidates.jsonl`; `summary.md`; `expectations.md`; `exploratory.md`, `exploratory_N.jsonl` (with `--trial`, under `phase34/trial/`) | `--part`, `--workers`, `--limit`, `--trial` |
| `phase35_enigh2_extcf.py` | Post hoc, not specified in advance: the extended first step of Phase 34 on the Engel curves with two regressors, in a form adapted to the exogenous regressor of that application (README §12.32). It runs no search, refits no candidate and edits no file of the earlier phases; it imports `phase32_enigh2_distance.py` (and through it `phase28_enigh2.py` and `phase25_common.py`), `phase29_candidates.py`, `symiv.extcf` and `symiv.selection2`. `fit_extended_exog` is the adapted form: `symiv.extcf.fit_extended` step for step with the first-stage residuals of the endogenous regressors only, so that its design is the regression of the application's first step (the basis at the (J, q) that the first step chose and the residual spline of v_0), its products are `symiv.extcf.products` of v_0 and the two instrument columns (4 columns), LM2 is n R² of the first-step residual on them with the design partialled out, referred to chi-square with 4 degrees of freedom at `extcf.LEVEL_LM`, and x2 is the regression with the products among its controls. `--part check` writes, for each of the 24 runs, the standard deviation of both first-stage residuals, whether `fit_extended` and the adapted function reproduce the first step, and the degrees of freedom of each, and no value of the test. `--part records` stops with a message unless `--adapted` is given; with it, it writes one line per run: the first step refitted from the work seed, the adapted LM2 with its p-value, LM2/n and the two R², x2, R3 by `extcf.report3` with `select2` and `verdict2` on the candidates of the record of Phase 32, the functionals of x2 at the median point and over the interior, the distances between x2, the spline and the two selected formulas, for a half the Anderson–Rubin statistic of x2 on the other half, the checks against the record of Phase 32 (`first_step_reproduced`, `cf_info_ok`, `sd_cf_ok`, `functionals_cf_ok`, `holdout_cf_ok`, `selection_ok`, `n_ok`, `products_full_rank`) and, under `not_the_rule`, two Wald tests of the products (clustered by sampling unit; robust to heteroskedasticity) and LM2 with the wage instrument only. `--part report` writes the summary from those records and, for the reading rule, from `null.jsonl`. `--part null` is the calibration where the control-function condition holds: for each share, on the whole sample and on the first half, outcomes generated from the first-step fit of the run under schemes A, B and C (the module docstring), and for each draw the adapted LM2, the Wald tests, x2 and the distances from the truth, with the first step cross-validated again (`main`) and at the (J, q) of the run (`fixed`); it writes `null.md`, with the reading rule, before its first draw and again at the end. `--part toy` runs the toy design (the generator of `tests/test_multi_exog.py` with the scale of the noise a parameter) and writes `null.md` again; `--part nullreport` writes `null.md` from `null.jsonl` and `toy.jsonl` only. `check`, `records`, `null` and `toy` are resumable: what has a record is skipped | `phase28/runs.jsonl`; `phase32/records.jsonl`; `data/enigh2022.csv`; for `report`, its own `records.jsonl` and `null.jsonl`; for `nullreport`, its own `null.jsonl` and `toy.jsonl` | `phase35/check.jsonl`; `null.jsonl`; `toy.jsonl`; `null.md`; `records.jsonl`; `summary.md` | `--part`, `--adapted`, `--shares`, `--samples`, `--out`, `--draws`, `--schemes`, `--workers` |
| `phase36_listfirst.py` | Exploratory, not specified in advance, on used samples; nothing it writes is evidence (README §12.33). It runs no search, refits no candidate and edits no file of the earlier phases. `--part load` reads the 4,032 candidate records once into `cache.pkl`, a derived file that git ignores; every other part that needs the records calls the same function, which reads the cache where it exists, so the cache has to be deleted after the records change. `--part pairs` draws each of the 2,688 samples of laws of the class again from its seed and evaluates the formula of P, that of LT and the candidate with the true form. `--part onereg` draws the samples of Phases 17, 18 and 24 again, fits the first step of P and the control-function baseline of those evaluations, evaluates the saved candidates at their saved constants and computes their distances. `--part tables` reproduces the arms P, LT, T and ST and compares them with the analysis records, writes why P and LT differ, the J test of the records, the base rates of the distance verdict, the counts by law with a bootstrap over laws and samples, the distance rule on the one-regressor evaluations, and 34 families of rules: a rule is a list of stages (a pool of candidates, a criterion, a level of the J test, a distance) and a fallback (the spline, or the extended first step of Phase 34); the constants are chosen on the samples of even seed index and scored on the odd ones, and every setting is recorded. `pairs` and `onereg` skip what has a record | `phase29/candidates.jsonl` (or its gzip copy), `phase30/candidates.jsonl`, `phase31/candidates.jsonl`, `phase34/candidates.jsonl`; `analysis.jsonl` of Phases 26, 27, 30, 31 and 34; `phase33/diag.jsonl` and `lm2.jsonl`; `phase26/laws.json`; for `onereg` and its tables, `arms.jsonl` and `analysis.jsonl` of Phases 17, 18 and 24; simulated samples | `phase36/listfirst/cache.pkl` (not committed); `pairs.jsonl`; `onereg.jsonl`; `exploratory.md`; `rules.jsonl` | `--part`, `--limit` |
| `phase36_strength.py` | Descriptive (README §12.33): the first-stage statistics of the simulated samples and of the sample of Phase 28 in conventional units. `--part run` draws each of the 4,032 samples of Phases 26, 27, 30, 31 and 34 again from its seed and computes, from the regressors and the instruments alone, the partial R², the F on the own linear instrument, on the linear instruments and on P's basis, the Cragg–Donald, Sanderson–Windmeijer and Montiel Olea–Pflueger statistics, and the difference of the F on the basis from that of the candidate record; resumable. `--part enigh` computes the same for the first stage of Phase 28, with household size partialled out and with variances clustered by sampling unit; it reads `data/enigh2022.csv` and is skipped with a message when the file is absent. `--part report` writes the medians by cell and the report; the prose of its section 4 is fixed text in the script | the candidate records of Phases 29, 30, 31 and 34; simulated samples; for `enigh`, `data/enigh2022.csv` | `phase36/strength/samples.jsonl`; `enigh.jsonl`; `cells.jsonl`; `strength.md` | `--part`, `--limit` |
| `phase36_strength_table.py` | Writes Table S101 of the record supplement from the medians by level, number of regressors and sample size; nothing is computed | `phase36/strength/cells.jsonl` | `paper/tables/supp_strength.tex` | none |
| `phase36_inference.py` | Exploratory, not specified in advance, on used samples; nothing it writes is evidence (README §12.33). It runs no search. `--part run` takes the samples of Phases 26 and 27 in blocks (the order is in the docstring; blocks 1 to 5 are the 168 samples of the committed run), splits each in halves, selects a form on one half among the library, short-listed on that half, and the templates by the criterion of P, estimates it on the other half with P's instrument basis and with a small polynomial one, and writes the elasticities at the median point and on average with a standard sandwich and a misspecification-robust standard error, in both directions; beside them the same with the search formulas of the record among the candidates (marked as contaminated: they were found on the full sample), the same-sample estimates and the true form. `verify` compares the standard errors with the spread over new draws for five fixed pairs of a law and a form; `pseudo` computes the value to which a selected wrong form converges; `boot` a bootstrap of the spline on nine samples; `flags` checks again whether each selected form reproduces the law; `report` writes the tables, whose section 0 is fixed text in the script; `count` prints the order of the run. `run`, `verify`, `pseudo`, `boot` and `flags` skip what has a record | `phase29/candidates.jsonl` (the plain file, not the gzip copy: unpack it first); `phase26/laws.json`; its own records; simulated samples | `phase36/inference/split.jsonl`; `verify.jsonl`; `pseudo.jsonl`; `boot.jsonl`; `flags.jsonl`; `results.md` | `--part`, `--workers`, `--blocks`, `--limit`, `--reps` |
| `phase36_pcf.py`, `phase36_pcf_report.py` | Exploratory, on used samples; nothing it writes is evidence (README §12.33). Every recorded candidate of the samples of Phases 26, 27, 30, 31 and 34 (Part F) estimated by `symiv.pcf` beside the control spline, with the selections and the true form; no search | the candidate records of those phases; samples drawn again from their seeds | `phase36/pcf/pcf.jsonl` (committed as `pcf.jsonl.gz`), `exploratory.md` | `--part run` or `report`; `--workers`, `--limit`, `--out`; `--max-priority 3` leaves out the 792 samples of Phase 30 (the committed run) |
| `phase36_pcf_lf.py`, `phase36_pcf_lf_report.py`, `phase36_pcf_lfg.py` | Exploratory: a lack-of-fit test of the selected, the listed and the true form against the first step with the residuals taken as data, verdicts built on it, and the tests of `symiv.lackfit` with the estimation of the first stage in the variance (`lfg`; `--part size` prints the rejection rates kept as `lfg_size.txt`) | `phase36/pcf/pcf.jsonl`; samples drawn again | `phase36/pcf/lf.jsonl`, `lf.md`, `lfg.jsonl` | `--part`; `--workers`, `--limit`, `--out` |
| `phase36_pcf_verify.py`, `phase36_pcf_starts.py` | Exploratory checks: an independent recomputation of the estimates on a few samples without `fit_pcf`; how often the selection changes with one start only (prints, fits nothing) | `phase36/pcf/pcf.jsonl`; samples drawn again | `phase36/pcf/verify.jsonl`; stdout | `--limit` |
| `phase36_formula.py` | Exploratory: `fit_formula` on 864 used samples of Phases 26, 27 and 34 with the saved search fronts of their records, a rehearsal of F before Phase 37 | the candidate records of those phases, `phase36/pcf/`; samples drawn again | `phase36/formula/formula.jsonl`, `exploratory.md` | `--part run` or `report`; `--workers`, `--indices` (4), `--limit` |
| `phase36_pcf_boot.py` | Exploratory: bootstrap intervals that repeat the selection (199 resamples) on 456 used samples, and the interval that F reports | the records above; samples drawn again | `phase36/inference/boot_pcf.jsonl` (committed as `.gz`), `boot_pcf.md` | `--part run`, `report` or `count`; `--workers`, `--indices` (the committed run: 4), `--limit`, `--out` |
| `phase36_enigh_formula.py`, `phase36_enigh_boot.py`, `phase36_enigh_size.py` | Post hoc: `fit_formula` on the two-regressor Engel curves of Phase 28 (all households and the halves, with the saved fronts), its bootstrap intervals and the distance of the formulas from the spline, and household size as a difference between whole sizes; no search | `data/enigh2022.csv`; `phase28/runs.jsonl` and its search fronts | `phase36/enigh/runs.jsonl`, `summary.md`; `boot.jsonl`, `boot.md`; `size.jsonl`, `size.md` | `--part run` or `report`; `--shares`, `--workers`, `--limit` (the first) |
| `phase36_enigh_distance.py` | Post hoc, written after the results had been read. The default part refits the formula of each share on all households with the saved fronts (`fit_formula`, the seed of the run record) and writes its distance from the first step over the interior households, centred at zero as `phase36_enigh_boot.py` records it (and checked against that record) and uncentred, the mean difference and the standard deviation of the first step, in points of the budget; the formula of food away from home refitted by `symiv.pcf.fit_pcf` on all households and on each half from four starting values; and its profile, the residual sum of squares with the second constant fixed on a grid from 2.60 to 2.90 in steps of 0.0005. `--part boot`: the two constants of that formula over 100 resamples of the primary sampling units, refitted from the four starts in each. No search; both parts overwrite their files | `data/enigh2022.csv`; `phase28/runs.jsonl` and its search fronts; `phase36/enigh/runs.jsonl`, `boot.jsonl` | `phase36/enigh/distance.jsonl`, `distance.md`; `constants_boot.jsonl`, `constants_boot.md` | `--part` (`distance`, the default, or `boot`) |
| `phase36_enigh_check.py` | Post hoc, written after the results of the application and of Phase 37 had been read: for each share and sample (24), the first step refitted as `fit_formula` fits it (the work seed of Phase 28, household size exogenous, clustered) with a check that its tuning is that of the record; the check of the control-function condition (`symiv.cfcheck.spline_j`) at it, with and without the first-stage correction, and at richer splines (J raised one and two steps on the grid 1, 4, 6, 8, 10, 12 with q held, and two steps with interactions of order two; 7 and 11 columns for the first-stage residual instead of 4, alone and with J raised two steps); P's own J test; what a draft rule of a later evaluation would report (`F3`); Hansen's J of the sieve on the moments alone (`symiv.cfcheck.moments_j`) at two bases; on each half, the Anderson–Rubin statistic on the other half of the sieve and of the first step, and for the sieve also with the variance of its estimate; on all households, the share, elasticity and dw/dlog h of the sieve with delta-method standard errors. One process; no search; it overwrites both files | `data/enigh2022.csv`; `phase28/runs.jsonl`; `phase36/enigh/runs.jsonl` | `phase36/enigh/check.jsonl`, `check.md` | none |
| `phase36_enigh_weights.py` | Post hoc, written after the results had been read: for each of the eight shares on all households, the first step at the tuning (J, q) of the record fitted by least squares without weights, as in the paper, and with the expansion factors of the survey as weights in the first stage and in the regression; the expenditure elasticity of each at the median household and averaged over the interior households, the average unweighted and weighted by the factors; the difference of the two fits over `--boot` resamples of the primary sampling units, with the tuning, the interior households and their factors held (99 in the committed run; the default is 199); and the two averages of the elasticity of the reported formula. One process; no search; it overwrites both files | `data/enigh2022.csv` (with its expansion factors); `phase36/enigh/runs.jsonl` | `phase36/enigh/weights.jsonl`, `weights.md` | `--boot`, `--shares` |
| `phase36_enigh_table.py` | Writes `paper/tables/app_main.tex` and `supp_app.tex` from the records (no longer printed in the paper or its supplement); computes nothing. It stops if a record is missing, if a formula differs between two files, if a distance does not reproduce the record, or if a first step of the check does not have the tuning of the record | `phase36/enigh/runs.jsonl`, `boot.jsonl`, `size.jsonl`, `distance.jsonl`, `check.jsonl` | `paper/tables/app_main.tex`, `supp_app.tex` | none |
| `phase37_laws.py` | Draws the 54 laws of Phase 37 before its specification; no sample of the design. `--part dry` prints the candidates and their screens, `draw --d 1` (2, 3) writes one file and refuses to overwrite it, `merge` writes `laws.json` | the library, the templates, `phase25_common` | `phase37/laws_d1.json` to `laws_d3.json`, `laws.json` | `--part`, `--d` |
| `phase37_designs.py` | Exploratory pilot before Phase 37: F without searches in the designs `skew` and `hfs` on laws of Phase 26 (groups A and C) and pilot seeds | `phase26/laws.json` | `phase37/pilot/designs.jsonl`, `designs.md` | `--part run` or `report`; `--workers`, `--indices` (4) |
| `phase37.py` | Phase 37, specified in its docstring before any sample was drawn (README §12.34): `count` (the design and its seeds), `check` (the draws), `run` (per sample: P with three searches by the code of `phase26.py`, its analysis, the candidate record of `phase29_candidates.py`, then F with its bootstrap, L, the true form and the adaptive sieve; resumable; reuses `search_cache/` where it exists), `analysis` (the expectations and the summary) | `phase37/laws.json`; its own records | `phase37/draws_check.md`; `runs.jsonl`, `analysis.jsonl`, `candidates.jsonl`, `formula.jsonl`, `search_cache/`; `expectations.md`, `summary.md` | `--part`; `--workers`, `--limit`; `--trial` (to `phase37/trial/`) |
| `phase37_tables.py` | The tables of the paper from the records of Phase 37, written and tested before any sample was drawn; refuses an incomplete run. `--laws` writes the tables of the laws alone | `phase37/*.jsonl`, `laws_d*.json` | `paper/tables/new_main.tex`, `new_rivals.tex`, `new_coverage.tex`, `new_expectations.tex`, `supp_new_bylaw.tex`, `supp_new_laws.tex` | `--trial` (to `paper/tables/trial/`), `--laws` |
| `phase37_tables_971.py` | The same tables from the 971 samples that have records, by the functions of `phase37_tables.py`, unchanged; written after the run | `phase37/*.jsonl` | `paper/tables/new_main.tex`, `new_rivals.tex`, `new_coverage.tex`, `new_expectations.tex`, `supp_new_bylaw.tex` | none |
| `phase37_figures.py` | Figures S1 and S2 of the supplement (`fig:new-n`, `fig:new-d`), written after the run: median errors over n (the three base designs) and over d (the five designs where the condition holds), by group | `phase37/*.jsonl` | `paper/figures/new_curve_n.pdf`, `new_curve_d.pdf`; PNG copies `phase37/new_curve_n.png`, `new_curve_d.png` | none |
| `phase37_posthoc.py` | Post hoc, after the results were read: every part of every expectation with an interval over laws, how often the true form is among the candidates, the size of the losses, the gap between the errors on listed laws and those on the development samples (sections 1 to 4 of `posthoc.md`); the ranges of the regressors by design, from the samples drawn again with nothing estimated (section 5); the median errors of every estimator in the design `hfs` (section 6); and the strong failure of the record, on the 216 development samples of the cells `het` and `het50` (section 7) | `phase37/*.jsonl`, `phase37/laws.json`; for the gap `phase26/laws.json` and `phase36/formula/formula.jsonl`; for section 7 `phase36/formula/formula.jsonl` and `analysis.jsonl` of Phases 26 and 34; for section 5 the samples of Phase 37, drawn again | `phase37/posthoc.md`, `paper/tables/supp_new_posthoc.tex` (no longer printed in the supplement) | none |
| `phase37_snr.py` | Post hoc, after the results were read: the ratio of the standard deviation of each law on the reference sample of its generator to that of the error (0.943 in every design), the 18 laws of each group split into thirds by it, and by third, in the five designs where the condition holds, the samples, the reported formulas and those within 0.2 of the law, the median function and elasticity errors of F and of the spline, their ratio and how often F is closer; and the errors by law. Estimates nothing | `phase37/laws.json`; the 971 samples (`phase37.load`) | `phase37/snr.md`, `paper/tables/supp_snr.tex` (`tab:new-snr` of the supplement) | none |
| `phase37_checkn.py` | Development, post hoc, written after the check had been applied to the application: for each law of Phase 37 with one or two regressors (36), one new sample of n = 32,000 of the design `base` (the condition holds) and one of `hfs` (it fails), seed index 0 under the tag `phase37/checkn`; the first step as `fit_formula` fits it, the check (`symiv.cfcheck.spline_j`) and Hansen's J of the sieve (`moments_j`) at that spline and with J raised two steps on the grid 1, 4, 6, 8, 10, 12. A sample whose outcome is not finite is recorded as skipped. Resumable; `--report` writes the report from the records only | `phase37/laws.json` | `phase37/cfdev/checkn.jsonl`, `checkn.md` | `--report`, `--limit` |
| `phase37_cfdev.py`, `phase37_cfdev_report.py` | Development, post hoc, on the 971 samples of Phase 37 (drawn again, with the saved fronts and the library forms of the run records; no search, and no record of Phase 37 changed): per sample, F refitted (`same`), the translog and Cobb–Douglas regressions with the control spline, the procedure with the templates as its only candidates, the average of the candidates' formulas by BIC weights, a formula that ignores the endogeneity, the test LM2 and the extended first step of `symiv.extcf`, and a pairs bootstrap of the first step with its tuning held (199 resamples). `--part report` (the function `report` of `phase37_cfdev_report.py`) joins these records, those of `phase37_splinej.py` and those of Phase 37, and describes; its rules are candidates for a later evaluation, not results. Resumable | `phase37/laws.json`, `runs.jsonl`, `formula.jsonl`, `search_cache/`; for the report also `analysis.jsonl`, `candidates.jsonl` (through `phase37.load`) and `phase37/cfdev/splinej.jsonl` | `phase37/cfdev/records.jsonl`, `report.md` | `--part` (`run` or `report`), `--workers`, `--limit`, `--only` |
| `phase37_splinej.py` | Development, post hoc: the check of the control-function condition (`symiv.cfcheck.spline_j`) on the 971 samples, with the first step exactly as `fit_formula` computes it (the work seed of Phase 37): the corrected statistic, its rank and p-value, and the naive one. Resumable; one process | `phase37/laws.json`, `formula.jsonl` | `phase37/cfdev/splinej.jsonl` | none |
| `phase37_cfdev_tables.py` | Development, not pre-specified: three tables (no longer printed in the supplement; the baselines that use the control function, the coverage of the intervals of the spline and of what F reports, and how often the check rejects, by design and group), from the development records joined to the 971 samples (`phase37_cfdev_report.joined`), and the numbers that the text of the paper cites, printed; estimates nothing. The rows of the less smoothed splines enter `supp_cfdev_intervals.tex` only if `splineci.jsonl` has records for at least 99% of the samples; the committed table has them | `phase37/cfdev/records.jsonl`, `splinej.jsonl` and, where it exists, `splineci.jsonl`; `phase37/runs.jsonl`, `formula.jsonl` and the 971 samples (`phase37.load`) | `paper/tables/supp_cfdev_baselines.tex`, `supp_cfdev_intervals.tex`, `supp_cfdev_check.tex` | none |
| `phase37_splineci.py` | Development, post hoc: the pairs bootstrap of `phase37_cfdev.py` (199 resamples) with the columns per regressor of the spline raised one and two steps on the grid 1, 4, 6, 8, 10, 12, q held ("u1", "u2"): the 95% percentile intervals of the elasticities at the points of `phase36_inference`, their hits of the truth and the errors of the undersmoothed spline. Resumable | `phase37/laws.json`; the tuning of `phase37/cfdev/records.jsonl` | `phase37/cfdev/splineci.jsonl` | `--workers`, `--limit` |
| `phase37_sens.py` | Post hoc: the sensitivity of F to three of its fixed choices on the 324 samples of the cells `base1000` and `weak`: 20 or 80 library forms instead of 40 (`lib20`, `lib80`), the formulas of the saved fronts with at most 10 nodes (`size10`), the bootstrap repeating the selection among 3 or 10 forms instead of 5 (`top3`, `top10`), and F refitted as in Phase 37 (`base`). No search. Resumable; `--part report` writes the report | `phase37/laws.json`, `runs.jsonl`, `formula.jsonl`, `search_cache/` | `phase37/sens/records.jsonl`, `report.md` | `--part` (`run` or `report`), `--workers`, `--limit` |
| `phase37_seeds.py` | Development, post hoc: how much what the procedure reports depends on the run of the searches, which run on several threads and are not reproducible from their seed. On the 54 samples of the cell `base1000` with seed index 0 (`--part sim`) and on the eight shares of the application on all households (`--part app`), the three searches are run twice more (runs 1 and 2, seeds derived from the tag `phase37/seeds`) on the same first step and with the library forms of the record, and the procedure is fitted with each set of fronts; run 0 is the record. Recorded: the selected formula, its form, its verdict, its errors (simulation) and the elasticities. Its fronts are saved per unit. Resumable; `--part report` writes the report | `phase37/laws.json`, `runs.jsonl`, `formula.jsonl`; for the application `phase28/runs.jsonl`, `phase36/enigh/runs.jsonl` and `data/enigh2022.csv` | `phase37/seeds/sim.jsonl`, `app.jsonl`, `cache/`, `report.md` | `--part` (`sim`, `app` or `report`), `--workers`, `--limit` |
| `phase38_laws.py` | Draws the 72 laws of Phase 38 before its specification; no sample of the design and no estimate. Groups A, B and C by the generator of `phase37_laws.py`, imported and not changed, with new seeds and the laws of Phase 37 among the forms that may not be drawn again; with two and three regressors the listed laws in six strata (sum, product, CES, maximum, minimum, template), a template being allowed the form of an earlier law; with one regressor the listed laws are not compared with the earlier laws (the docstring says why); group N is each law of A plus a wave in the first regressor of 0.10 or 0.25 of its standard deviation. `--part draw --d 1` (and 2, 3) refuses to overwrite its file; `--part merge` writes the file the phase reads | `phase37/laws.json` | `phase38/laws_d1.json`, `laws_d2.json`, `laws_d3.json`, `laws.json` | `--part` (`draw` or `merge`), `--d` |
| `phase38.py` | Phase 38, specified in its docstring before any sample was drawn (README §11): `count` (the design and its seeds), `check` (the draws), `run` (per sample: the computations of `phase37.sample_task`, of `phase37_cfdev.task` and of `phase37_splineci.task`, imported unchanged; the check `symiv.cfcheck.spline_j`; in the cells `base` and `noisy` the procedure with the sample split in two at random, H; and, recorded without being part of a rule, the check with other bases, Hansen's J of the sieve, F with a penalty on the structure of the formula and the intervals of F at the quartile points), `analysis` (F3 and the fourteen expectations). Resumable; needs Julia. `--trial` runs 12 samples on another seed index, a test of the code that the analysis never reads | `phase38/laws.json` | `phase38/draws_check.md`; `runs.jsonl`, `analysis.jsonl`, `candidates.jsonl`, `formula.jsonl`, `extras.jsonl`, `split.jsonl`, `search_cache/`; `expectations.md`, `summary.md`; with `--trial`, the same under `phase38/trial/` | `--part` (`count`, `check`, `run` or `analysis`), `--workers`, `--limit`, `--trial` |
| `phase38_tables.py` | The tables of the paper on Phase 38 from its records, written after the run had ended and its expectations had been read. It calls the functions of `phase38.py` (imported, not changed) and those that format the tables of `phase37_tables.py`, and adds no estimate: every figure is a count or a median over the records, or an interval over laws by `phase38.law_interval`. It accepts 791 or 792 complete samples, writes that count in the first line of each file but that of the laws, and writes nothing if more samples lack their records | `phase38/runs.jsonl`, `analysis.jsonl`, `candidates.jsonl`, `formula.jsonl`, `extras.jsonl`, `split.jsonl`, `laws.json` | `paper/tables/second_expectations.tex`, `second_main.tex`, `second_verdicts.tex`, `second_coverage.tex`, `supp_second_laws.tex`, `supp_second_rivals.tex`, `supp_second_byd.tex`, `supp_second_split.tex`, `supp_second_points.tex`, `supp_second_lawci.tex` | none |
| `phase39.py` | Phase 39, specified in its docstring before any model was fitted on its three samples (README §11): `count` (the units and their seeds; fits nothing), `run` (per unit: the control-function spline, the library forms, the templates and three searches, `fit_formula`, the check, P and its J test, the verdict of F3, the Working–Leser and quadratic forms, the functionals at the quartiles with their intervals; for the splits, the whole procedure on each half, the Anderson–Rubin statistic on the other half and the split procedure H in both directions), `analysis` (the seven expectations, from the records only), `trial` (the whole program on the development sample). Resumable; needs Julia | `data/candidates/engel95_bck2007/engel95.csv`, `engel_bdp1998/bdp-data.asc`, `engel_shiw_bn2015/bn-data.csv`; for the trial, `gasoline_hv2018/gasoline_demand.csv` (§2) | `phase39/runs.jsonl`, `splits.jsonl`, `search_cache/`, `expectations.md`, `summary.md`; the trial under `phase39/trial/` | `--part` (`count`, `run`, `analysis` or `trial`), `--workers`, `--trial-fast` (the trial only), `--only`, `--limit` |
| `phase39_tables.py` | Phase 39: the tables of the paper and its supplement on the application to food Engel curves, written after the results had been read. It imports `phase39.py` unchanged, refuses an incomplete run, and adds no estimate; whether a half has the form of the whole sample is not saved in the records, so it computes it again with `phase39.same_form`, as the analysis does. `--facts` prints the figures that the text of the paper quotes and writes nothing | `phase39/runs.jsonl`, `splits.jsonl` | `paper/tables/engel_expectations.tex`, `engel_main.tex`, `supp_engel_units.tex`, `supp_engel_elast.tex`, `supp_engel_quartiles.tex`, `supp_engel_textbook.tex`, `supp_engel_halves.tex`, `supp_engel_split.tex` | `--facts` |
| `phase39_shape.py` | Post hoc, a diagnostic: every formula selected in Phase 39 (21 units and 30 half samples) evaluated on 400 points between the 1st and the 99th percentile of expenditure of its sample: whether the share stays in [0, 1], whether it is monotone, and the range of the implied elasticity. Reads records only; fits nothing | `phase39/runs.jsonl`, `splits.jsonl` | `phase39/shape.md` | none |
| `phase37_figures_se.py` | Post hoc, descriptive: the sampling error of the medians drawn in the two figures of Phase 37, by a bootstrap over laws (2,000 draws, seed 20261225): the standard error of the logarithm of each median of the procedure and of the control-function spline, and of the logarithm of their ratio | `phase37/*.jsonl` | `phase37/figures_se.md` | none |
| `phase40_dev.py` | Phase 40, development, post hoc, on the samples of Phases 37 and 38 drawn again with their saved fronts (no search but in `--part pooled`; no earlier record changed): the averages of the forms that pass the two tests among the 1, 3, 5 or all candidates, with the lack-of-fit test against the basis of the first step or a richer one; the averages without the tests; rivals that use the same control function (a polynomial in logs chosen by BIC, fractional polynomials, a stepwise selection from a dictionary); the listed candidates alone; bootstrap intervals that hold the tests of the sample or repeat them in each resample; the two tests at the true form; and, on 54 samples, the nine fronts of three runs of the searches pooled. Resumable | the records and fronts of Phases 37 and 38, `phase37/seeds/` | `phase40/dev/records_37.jsonl`, `records_38.jsonl`, `pooled.jsonl`, `report.md` | `--design 37` or `38`; `--part run`, `pooled` or `report`; `--workers`; `--limit` |
| `phase40_tables.py` | `tab:dev-main` and `tab:dev-cover` of the supplement from the records of `phase40_dev.py`; `--facts` prints the numbers that the text quotes and writes nothing | `phase40/dev/` | `paper/tables/dev_main.tex`, `dev_cover.tex` | `--facts` |
| `phase40_size.py` | Phase 40, the two tests and the check at fixed forms, specified in its docstring before it was run: `count` (238 cells, 160,400 replications, the seeds), `time`, `run` (one process, resumable in chunks: in each replication one form is estimated as the procedure estimates a candidate, with the lack-of-fit test against the basis of the first step and against the richer one, the J test, the check, and the delta-method interval of the elasticity; in a subset a bootstrap interval) and `report` | `symiv`, the design of Phases 37 and 38 | `phase40/size/records.jsonl`, `report.md` | `--part count`, `time`, `run` or `report` |
| `phase40_size_tables.py` | `tab:size-main` of the paper and the tables `tab:size-*` of the supplement from the records of `phase40_size.py`; `--facts` prints the numbers that the text quotes | `phase40/size/records.jsonl` | `paper/tables/size_main.tex`, `size_forms.tex`, `size_power.tex`, `size_fail.tex` | `--facts` |
| `phase41.py`, `phase41_expect.py` | Phase 41, specified in the docstring of `phase41.py` before any replication of its design was run: a Monte Carlo calibrated to the three household samples of Phase 39 (24 cells, 9,600 replications; the tested average with the interval that repeats the tests, the first-formula rule, the splines, the textbook forms with the same control function and the rivals of Phase 40) and the application again (four units of x, a covariate, the textbook forms with their intervals), with 14 and 4 expectations; `phase41_expect.py` scores them from the records. The committed run: 9,600 replications, none failed | `symiv`, the three data files of §2 | `phase41/mc.jsonl` (committed as `mc.jsonl.gz`), `app.jsonl`, `report.md`, `expectations.md`; `phase41/app_cache/` (the fronts of the searches of the application); `phase41/trial/` (trials of the code, outside the design) | `--part count`, `calib`, `trial`, `app`, `run` or `report`; `--workers` |
| `phase41_tables.py` | Written after the results had been read; adds no estimate. `tab:calib-cover` of the paper and `tab:engel2-main`, `tab:engel2-units` and the tables `tab:calib-*` of the supplement from the records of Phase 41; `--facts` prints every number that the text quotes (the calibration, the errors and the paired counts by cell, the coverage and length of every interval, the rejection rates, the application by unit, the shape) and writes nothing | `phase41/mc.jsonl`, `app.jsonl`, `shape.jsonl` | `paper/tables/calib_error.tex`, `calib_elast.tex`, `calib_cover.tex`, `calib_tests.tex`, `calib_intervals.tex`, `calib_variants.tex`, `engel2_main.tex`, `engel2_units.tex` | `--facts` |
| `phase41_shape.py` | Not part of the specification, a diagnostic: fits the 15 units of the application again as `phase41.py` does, from the saved fronts and with no search, checks that the values at the quartiles are those of the record (they are, exactly), and evaluates the average, its member forms, the textbook forms and the two splines at every household between the 1st and the 99th percentile of expenditure: whether the share stays in [0, 1], whether it decreases, and the range and sign of the implied elasticity | `phase41.py`, `phase41/app_cache/`, the three data files of §2 | `phase41/shape.jsonl`, `shape.md` | `--workers` |
| `phase40_region_tables.py` | `tab:region-main` of the paper: the procedure of the paper (the tested average of five with the richer basis, and its interval) on the samples of Phases 37 and 38, by group of laws, with the spline, the average without the searches, the first-ranked formula and three rivals; reads the records of the development comparison through the functions of `phase40_dev_report.py` and `phase40_tables.py` and adds no estimate; `--facts` prints the numbers of Section 8 of the paper | `phase40/dev/records_37.jsonl`, `records_38.jsonl` | `paper/tables/region_main.tex` | `--facts` |
| `phase40_region_se.py` | Written after the results had been read: for every ratio of median errors and every coverage rate that Section 8 of the paper quotes, the number of laws behind it and a bootstrap over laws (2,000 draws, seed fixed); reads the records of the development comparison through `phase40_tables.py`, fits nothing | `phase40/dev/records_37.jsonl`, `records_38.jsonl` | `phase40/dev/region_se.md` | |
| `phase42.py`, `phase42_expect.py` | Phase 42, specified in the docstring of `phase42.py` before any replication of its design was run: the procedure of Phase 41, unchanged, with two regressors, in a Monte Carlo calibrated to the household survey of Phase 28 (19 cells at 2,000, 8,000 and 32,000 households, 3,660 replications; the splines, the templates by BIC, the fixed textbook forms, polynomials in logs without and with products, post-lasso, fractional polynomials, a stepwise regression, least squares, two-stage least squares and a sieve on the moments alone; intervals for the procedure and the rivals), a block on the constants of the procedure (300 units) and one with 399 resamples (60), and the applications (the eight shares of the survey; the three samples of Phase 39 with 999 resamples), with 18 and 5 expectations; `phase42_expect.py` scores them from the records. `--part count` lists the cells and checks that the seeds are distinct and that its estimator and interval equal those of `phase41.py` on a sample with one regressor. The committed run: 4,020 units of the Monte Carlo, none failed; 4 of the 11 units of the application, the other seven by `phase42_shares.py` | `symiv`, `phase41.py`, `data/enigh2022.csv`, the three data files of §2, `phase42/calibration.json`, `phase41/app_cache/` (the fronts of the Engel samples) | `phase42/mc.jsonl`, `sens.jsonl`, `b399.jsonl`, `app.jsonl`, `report.md`, `expectations.md`; `phase42/app_cache/` (the fronts of the searches on the survey); `phase42/trial/` (trials of the code, outside the design) | `--part count`, `calib`, `trial`, `timing`, `run`, `app`, `report`; `--workers` |
| `phase42_shares.py` | A correction of an error of the code of `phase42.py`, which is kept as committed: the application of Phase 42 on the seven shares other than food at home. It runs `phase42.app_task` with the points of evaluation computed by the same lines as `phase42.Cal.__init__` and nothing of the calibration; the units, the seeds, the 399 resamples, the records and the runner are those of `phase42.py`. `--check` compares its points with those of `phase42.py` on food at home (equal). Committed before any result of the phase was read | `phase42.py`, `data/enigh2022.csv` | `phase42/app.jsonl` (appended), `phase42/app_cache/` | `--check`; `--trial SHARE:ROWS` with `--fast`; `--workers` |
| `phase42_tables.py` | Written after the results had been read; adds no estimate. The tables `tab:multi-*` of the paper and of the supplement from the records of Phase 42, by the functions of `phase42.py`; writes also `phase42/facts.md`, every number that the text quotes (`--facts` writes that file only) | `phase42/mc.jsonl`, `sens.jsonl`, `b399.jsonl`, `app.jsonl`, `expectations.md` | `paper/tables/multi_accuracy.tex`, `multi_coverage.tex`, `multi_n.tex`, `multi_variants.tex`, `multi_search.tex`, `multi_sens.tex`, `multi_app.tex`, `multi_app_engel.tex`, `multi_expect.tex`; `phase42/facts.md` | `--facts` |
| `phase43_scope.py` | Phase 43, scoping only: the signal, the first stages and one run of the procedure on two public samples of plants | `data/production/` (fetched by hand, `data/production/README.md`) | `phase43/scope_numbers.json`, `scope_smoke.jsonl` | `--part signal`, `smoke` |
| `phase44.py`, `phase44_expect.py` | Phase 44, specified in the docstring of `phase44.py` before any replication of its design was run (commit `48f9c12`): the procedure of Phases 41 and 42, unchanged, with its searches in every replication, against the polynomial with its degree by BIC, AIC and cross-validation, averages over degrees, a choice among the templates, the first-ranked form and the average without the tests, two pretest rules and a post-lasso; 52 cells and 17,411 units in six blocks (the Monte Carlo at 2,000 and 8,000 households; samples drawn from the survey; the control spline; 399 resamples; the size of the tests up to 32,000 households; the applications again). `phase44_expect.py` scores the expectations H1 to H13. The committed run: 17,411 units in one pass, none failed; ten of the 13 expectations met. A defect, not corrected: `app_task` writes the number of rows into the field by which a unit is recognised as done, so a run started again during or after the block of the applications computes their 11 units again (§5.4, step 37) | what Phase 42 reads, `phase42/app.jsonl`, `phase44/calibration.json` | `phase44/mc.jsonl` (committed as `mc.jsonl.gz`), `survey.jsonl`, `ctrl.jsonl`, `b399.jsonl`, `size.jsonl`, `app.jsonl`, `report.md`; `phase44/expectations.md` | `--part count`, `calib`, `trial`, `run`, `report`; `--workers` |
| `phase44_tables.py` | Written before the run of Phase 44 had ended and tested on trial and synthetic records only; adds no estimate. The tables `p44_*` of the paper and of the supplement and three figures from the records of Phase 44, and `phase44/facts.md`, every number that the text quotes. It reads the records of the design only if `phase44/logs/chain_done.txt` exists, the file that the job chain writes at its end; `--partial` reads them without it, which a rerun that does not go through the job chain needs | `phase44/*.jsonl`, `report.md`, `expectations.md` | `paper/tables/p44_*.tex`, `paper/figures/p44_*.pdf`, `phase44/facts.md` | `--facts`, `--partial`, `--dir`, `--out` |
| `phase44_main_tables.py` | Written after the results had been read; reads no record and computes no number. The four compact tables of Section 5 of the paper, each entry a cell of a table of `phase44_tables.py` copied as text; a cell that is not found by its row names stops it | `paper/tables/p44_*.tex` | `paper/tables/p44_main_ratio.tex`, `p44_main_search.tex`, `p44_main_cover.tex`, `p44_main_size.tex` | none |
| `fetch_waves.py` | The public files of Phase 45: four waves of the household survey and the consumer price indices of the cities, from INEGI (§2); skips what is there | `data/enigh2022.csv` (for the columns), the network | `data/enigh2016.csv`, `enigh2018.csv`, `enigh2020.csv`, `enigh2024.csv`, `inpc_cities.csv`, `inpc_state_wave.csv` | `--only waves`, `prices`; `--structure` |
| `phase45_tables.py` | Written after the results had been read; records only, no estimate. The table of Section 7.2 of the paper (`paper/tables/p45_main.tex`), the three tables of its supplement (`p45_annual.tex`, `p45_cumulative.tex`, `p45_tests.tex`) and `phase45/facts.md`, the numbers the text quotes; every entry it prints is checked against `report.md` and `expectations.md` as rounded there (896 entries, none differing), and it stops if one differs | `--out` (tables and facts to another folder) |
| `phase45.py`, `phase45_expect.py` | Phase 45, specified in the docstring of `phase45.py` before any wave other than 2022 was read (commit `e44d92c`): the bias of the consumer price index from the drift of the food Engel curve over five waves, by the linear form of Hamilton and Costa by two-stage least squares, the quadratic, the procedure of the paper (wave effects, the relative price of food and state dummies as additive exogenous terms projected out with the control columns), the splines, the polynomial and a post-lasso; 199 resamples of whole sampling units within each wave; nine units. `--check` verifies that without the additive terms its lines give the estimate of `phase42.estimators` on the same sample. `phase45_expect.py` scores the decision rule (on the interval of the paired difference between Hamilton's annual bias and the procedure's) and the expectations X1 to X3 | `symiv`, `phase42.py`, `phase10_enigh.py`, the five waves and `data/inpc_state_wave.csv` | `phase45/app.jsonl`, `report.md`; `phase45/expectations.md`; checkpoints of the resamples in `phase45/ckpt/`, the fronts of the searches in `phase45/search_cache/` | `--part count`, `trial`, `run`, `report`; `--unit`, `--rows`, `--reps`, `--search`, `--check`, `--fast`, `--workers` |
| `paper/make_review_copies.py` (in `paper/`, not in `experiments/`) | Writes the sources of the anonymous review copies of the paper and of the supplement: the author, the date line and the address of the repository are replaced, and the macro `\commit` of `paper/preamble.tex`, which prints a commit hash in the paper, prints "a public commit" in the copies; the sections are the same files. It ends with a check that no identifying string is left. No result depends on it | `paper/main.tex`, `paper/supplement.tex`, `paper/sections/*.tex` | `paper/review-anon.tex`, `paper/review-anon-supp.tex` (git-ignored) | none |
| `smoke_pysr.py` | one end-to-end run, plain PySR against symbolic IV | | stdout | `--design --law --n --seed --niterations --maxsize` |
| `phase2.py` | Phase 2 Monte Carlo on D1 | | `phase2/runs.jsonl` | `--part main` or `--part sensitivity`, `--seeds` |
| `phase2_report.py` | | `phase2/runs.jsonl` | `phase2/summary.md` | |
| `phase3.py` | Phase 3 baselines, 15 methods | | `phase3/runs-{shard}.jsonl` | `--shard --of --deep-threads --limit` |
| `phase3_report.py` | | `phase3/runs-*.jsonl` | `phase3/summary.md` | |
| `phase4.py` | the searches of the full grid; saves every Pareto front | | `phase4/runs-{grid}-{shard}.jsonl` | `--grid breadth nscale nomax cf headline`, `--shard --of --limit --out-dir` |
| `phase4_analysis.py` | selection rules, metrics and diagnostics on the saved fronts; `--separation` computes Theorem 2's margins | `phase4/runs-*.jsonl`, `analysis.jsonl` | `phase4/analysis.jsonl`; `phase4/separation.json` | `--workers`, `--separation` |
| `phase4_report.py` | | `phase4/analysis.jsonl`, `separation.json` | `phase4/summary.md`, `fig_nscale_*.png`, `fig_separation_*.png` | |
| `phase5_inference.py` | inference after selection on fresh samples (Theorem 1 (iii)) | `phase4/runs-breadth-*.jsonl`, `analysis.jsonl` | `phase5/inference.jsonl` | `--workers --limit` |
| `phase5_split.py` | candidates from one sample, selection on another (Corollary 2.3) | `phase4/runs-nscale-*.jsonl` | `phase5/split.jsonl` | `--workers` |
| `phase5_identification.py` | the identification diagnostic on every breadth run (Proposition 5) | `phase4/runs-breadth-*.jsonl`, `runs-headline-0.jsonl`, `analysis.jsonl` | `phase5/identification.jsonl` | `--workers --limit --recompute` |
| `phase5_discrete.py` | a four-constant formula against four moments (Proposition 4) | | `phase5/discrete.md` | |
| `phase5_report.py` | | `phase5/*.jsonl` | `phase5/summary.md` | |
| `phase6_simulated.py` | demand with a cost shifter and labour supply: `--part search`, `analyze`, `report` | `phase6/runs-*.jsonl`, `analysis.jsonl` | `phase6/runs-{shard}.jsonl`, `analysis.jsonl`, `summary.md` | `--part --shard --of --workers --recompute` |
| `phase6_ak.py` | the Angrist–Krueger stress test | `data/ak91.dta` | `phase6/ak.json`, `ak.md` | |
| `phase6_engel.py` | Engel curves, 7 shares × 3 subsamples; `--synthetic` is a self-test on planted data | `data/engel95.csv`, `phase6/engel.json` (with `--reanalyze`) | `phase6/engel.json`, `engel.md`; `engel_synthetic.md` | `--data --shares --subsamples --logexp --instrument --kids --synthetic --reanalyze --out` |
| `phase7_budget.py` | search budget and templates: `--part search`, `analyze`, `report` | Phase 4 and Phase 6 fronts (base arms), `phase7/runs-budget.jsonl` | `phase7/runs-budget.jsonl`, `analysis.jsonl`, `budget.md` | `--part --limit --workers --out-dir --smoke` |
| `phase8_commonscale.py` | five versions of the selection statistic (two-step, common scale with the true and with the sieve variance, own scale, pilot robust weight) on the saved Phase 4 fronts with n ≤ 10,000; `--report` writes the summary | `phase4/runs-*.jsonl`, `phase4/analysis.jsonl` (for the check of its §1) | `phase8/commonscale.jsonl`; `phase8/summary.md` | `--workers --report --limit` |
| `phase8_hetero.py` | the same five statistics under conditionally heteroskedastic errors (D1 strong setting, error scaled by exp(het·Z − het²)): `--part search`, `analyze`, `report` | `phase8/runs-hetero.jsonl` | `phase8/runs-hetero.jsonl`, `hetero.jsonl`, `hetero.md` | `--part --workers --limit` |
| `phase8_sandwich.py` | the event of the reading of Theorem 2 for the pilot weight: for each of the 360 runs of the heteroskedastic design, the extreme eigenvalues of Ω\*^{1/2} Ω̂^{-1} Ω\*^{1/2} (the tightest constants λ₋, λ₊ of the sandwich), for the pilot weight against its limit and against the efficient weight, for a robust weight with the true errors, and for the second moment of the instruments; no searches | none: it regenerates the data of each run from its seed and draws a population sample of 10⁶ per cell (it does not read `runs-hetero.jsonl`) | `phase8/sandwich.jsonl`, `sandwich.md` | none |

A Phase 4 run record has the keys `grid, design, law, n, seed, setting, params, ops, gens, K, sieve, fronts, times,
errors`; `fronts` maps each generator (`plain`, `onestep`, `distill`, and `cf` in the control-function grid) to its
Pareto front as SymPy strings with complexities and PySR's own pick. The analysis row adds, per selection rule and
candidate set, the selected formula, its refitted constants, recovery, errors and the diagnostic outcome. A Phase 12
run record (`phase12/runs.jsonl`) has the same keys with the generators `plain` and `distill`; a row of
`phase12/arms.jsonl` has `candidates` (every distinct candidate with its sources, refit, J and score), `arms` (the
selection of each candidate set, with recovery and errors), `diagnostic` (the report of the primary set), `sieve`
(the errors of the sieve-2SLS curve) and `secs`. Phase 18 has one row per search in `phase18/runs.jsonl` (keys
`design, law, n, seed, setting, params, kind, grid, search, front, secs`, with `search` one of `s1`, `s2`, `s3`,
`m`, `e`, `f`, `u100`, `unorm`) and one row per sample in `phase18/arms.jsonl` (`cands`, every distinct candidate
scored once; `sets`, the selection and the report of each candidate set; `units`, the two searches on rescaled
data; `counts`, `K`, `weight_rank`, `secs`). Phase 24 has rows of the same form, with `seed_index` and
`search_seed` added to each search in `phase24/runs.jsonl` (`search` one of `s1`, `s2`, `s3`) and `seed_index`,
`fresh_seed`, `search_seeds`, `set_errors` and `search_errors` added to each sample in `phase24/arms.jsonl`; a row
of `phase24/analysis.jsonl` has the key, `seed_index`, `family` and `lam` of the law, `fresh_seed`, `est` (for
every selection and baseline: the errors in the sample, on the fresh sample, over the central 80% of x and of the
derivative, the elasticities at the quartiles, the size of the formula and its domain flags), `sets` (the verdicts,
the recovery of the form and both deviations of the check), `elast` (the quartiles of x, the law's values there,
the standard deviation of the law over the sample and the law's elasticities, null where skipped),
`first_stage_F`, `absent_baselines`, `times`, `failures`, `secs`, `secs_search` and `secs_scoring`.
Phases 26 and 27 keep one row per sample. A row of `runs.jsonl` has the key (`d`, `law`, `group`, `n`, `cell`,
`index`; `pi` in Phase 27), `original` (whether the arm O was run), `seed_text` (the text whose digest seeds the
sample), `work_seed`, `kind`, `K`, `weight_rank`, `oracle`, `searches` (for each search its `random_state`, seconds, the
number of formulas on its front and PySR's own pick; the fronts themselves are in `search_cache/`), `lib_top` (the
40 library forms kept), `secs` (pilot, first step, library), `n_candidates`, `n_not_finite`, `sets` (for P, T, LT,
ST and, where run, O: the selected formula as found and as refitted, its source, constants, nodes, J and score,
whether the true form is among the candidates and selected, the verdict, the S statistic and its critical value,
the number of forms not rejected and the largest distance among them, the first-stage F, the check and the amended
and positive verdicts, and the worker-seconds of the arm), `cands` (every distinct candidate, refitted once) and
`run_secs`; a failed attempt has the key and `error`. A row of `analysis.jsonl` has the key, `est` (for every selection, the
oracle and every baseline: the errors of `symiv.metrics_multi.multi_errors`), `best_candidate_error`, `sets`,
`failures`, `baseline_secs`, `run_secs`, `search_secs`, `gen_secs` and `analysis_secs`; a failed attempt has the key
and `exception`. In Phase 28 a row of `runs.jsonl` is a unit (`share`, `sample` one of `full`, `half1`, `half2`,
`rows`), with `n`, `psus`, `K`, `clustered`, `work_seed`, `weight_rank`, `cf_info` (the size of the first step and
the exogenous columns), `searches` (as in Phase 26), `lib_top`, `secs`, `n_candidates`, `n_not_finite`, `sets` (P, T, LT, ST; for P on
all households also the constants with their standard errors and Anderson–Rubin intervals, the reasons of the report,
the S statistic of every candidate (`checks`), the forms not rejected (`screened`), the check and their times),
`cands` and `run_secs`. A row of `analysis.jsonl` is either `part` = `full` (the median point and the interior box,
the share's mean and standard deviation, `est` with the functionals of every estimator at the median point and over
the interior, `baseline_info`, `failures`, `screened` and `set_range` for the forms not rejected, and times) or
`part` = `holdout` (`directions`: for each direction the Anderson–Rubin statistic of every estimator fitted on one
half and tested on the other, with its critical value).

---

## 5. Instructions

### 5.1 Install

From the repository root, with Python 3.12 on the path:

```
python -m venv .venv
.venv\Scripts\activate                     # Windows; elsewhere: source .venv/bin/activate
pip install -r replication/requirements-frozen.txt     # the exact environment of the reported runs
python -c "import pysr"                    # installs Julia 1.11 and SymbolicRegression.jl into .venv/julia_env (several minutes, needs network)
```

`pip install -e ".[search,dev,apps,deep]"` installs the newest versions within the bounds of `pyproject.toml`
instead of the frozen set. The `deep` extra (torch) is needed only for the DeepIV baseline of Phase 3; install the CPU
build with `--index-url https://download.pytorch.org/whl/cpu`.

### 5.2 Verify the installation

```
pytest                                     # expected: 213 passed, 10 deselected (times in §3.3)
pytest -m julia                            # the three PySR tests, about a minute (the Julia loss equals the Python criterion; the front is SymPy)
python experiments/smoke_pysr.py --design D1 --law power --n 2000     # about 6 minutes
```

The smoke test prints, for one D1 sample with the law 2x^0.7: plain PySR's own pick with its recovery flag and its
error ‖f̂ − f₀‖/sd(f₀); the symbolic-IV Pareto front scored by MMSC, best first, with J and the number of
constants p; the selected formula, its error and the outcome ("success" when the selection has the true form). The
formulas differ from run to run (§3.4). What should hold: the selection has the power form with constants near 2 and
0.7 and an error of a few hundredths of a sd, while plain PySR's pick, whether or not it has the power form, sits
farther from f₀ because it fits the conditional mean (0.093 against 0.014 in the run recorded for this guide).

### 5.3 Fetch the data

```
python experiments/fetch_data.py           # the four files of §2; needs the apps extra and network
```

Only Phase 6 (the Angrist–Krueger and Engel steps), Phase 10 (ENIGH and orange juice), the Phase 11 checks, calibrated simulation and orange-juice run, the Phase 12 steps on the applications (`phase12_enigh.py`, `phase12_apps.py`, `phase12_ak.py`) the check of Phase 15 on ENIGH (`phase15_enigh.py`), the ENIGH functionals of Phase 17 (`phase17_enigh.py`), the scripts of Phase 20, the application groups of `phase22_stable.py`, `phase28_enigh2.py`, `phase32_enigh2_distance.py`, `phase35_enigh2_extcf.py`, `phase36_strength.py` (`--part enigh` only) and the programs of Phase 36 on the application (`phase36_enigh_formula.py`, `phase36_enigh_boot.py`, `phase36_enigh_size.py`, `phase36_enigh_distance.py`, `phase36_enigh_check.py`, `phase36_enigh_weights.py`) read these files; every other step simulates its data.
`run_all` runs this command as its first step.

Phase 39 (`phase39.py`) reads other files, which this command does not fetch: three samples placed by hand in
`data/candidates/` (§2). `run_all` runs its steps only where the three files are in place.

### 5.4 The full rerun

This is the replication: every search and every analysis, from an empty results directory.

1. Move the committed results aside (or delete them; `git checkout -- experiments` restores the tracked ones at any
   time):

   ```
   python replication/clear_results.py                       # lists the result files: 301 in a clone of this commit
   python replication/clear_results.py --move-to replication/reference    # or --yes to delete
   ```

   The 301 are the files of the checksum list (§7) but for six that the script does not remove (the records
   and reports of Phase 40, in subfolders). They include `phase41/mc.jsonl.gz`, the compressed records of the Monte
   Carlo of Phase 41, from which the chain would otherwise restore the plain file. The script lists the files on disk, so in a working
   copy where a job is running it also lists that job's records, and where `phase29/candidates.jsonl` has been
   unpacked or rewritten (a file that git ignores, §7) it lists that file too. Three of the files are not written
   by the chain: the two of Phase 23, an exploratory diagnosis of the records of Phase 18 that the record does not use
   (`python experiments/phase23_diagnosis.py --part errors --workers 2`, then `--part report`, after step 14), and
   `phase29/reports.jsonl`, one line of a test of the optional part `--part S` of `phase29_candidates.py`; `git
   checkout -- experiments/phase23 experiments/phase29/reports.jsonl` restores them. `phase26/laws.json` is drawn
   again by the chain (step 20), and to run Phases 26, 27, 30, 31, 33 and 34 on the committed laws it should be restored before
   that step (`git checkout -- experiments/phase26/laws.json`). `phase29/candidates.jsonl.gz` is not removed by the
   script; step 23 writes the plain file from the records of steps 20 and 21, and the gzip copy then describes the
   committed runs, not the rerun. The records of Phase 36 are in subfolders, which the script does not see: move or
   delete `experiments/phase36/listfirst/`, `strength/`, `inference/`, `pcf/`, `formula/` and `enigh/` by hand, with
   `listfirst/cache.pkl` where it exists, or step 30 finds the committed records and skips its work. Of Phase 37 the
   script lists the records and reports directly under `experiments/phase37/` and also the four files of its laws
   (`laws.json`, `laws_d1.json`, `laws_d2.json`, `laws_d3.json`), which are data of step 31 and are not drawn again by
   the chain: restore them before that step (`git checkout -- experiments/phase37/laws.json
   experiments/phase37/laws_d1.json experiments/phase37/laws_d2.json experiments/phase37/laws_d3.json`; `run_all` does
   this when `laws.json` is missing). Its search fronts are in a subfolder: move `experiments/phase37/search_cache/`
   aside by hand, or step 31 reuses the committed fronts and runs no search (that is the check of §5.5). The records of
   its check at n = 32,000 and of its development are in a subfolder too: move `experiments/phase37/cfdev/` aside by
   hand, or step 31 finds the records of the check and skips it; with the folder moved aside, step 31 skips the tables
   of the development and the committed ones stay in `paper/tables/`. Of Phase 38 the script lists the four files of
   its laws (`laws.json`, `laws_d1.json`, `laws_d2.json`, `laws_d3.json`), which are data of step 32 and are not drawn
   again by the chain: restore them before that step (`git checkout -- experiments/phase38/laws.json experiments/phase38/laws_d1.json experiments/phase38/laws_d2.json experiments/phase38/laws_d3.json`; `run_all` does
   this when `laws.json` is missing). The script lists the records of its run too (`draws_check.md`, the six `*.jsonl`
   files, `expectations.md` and `summary.md`). Its search fronts are in a subfolder: move
   `experiments/phase38/search_cache/` aside by hand, or step 32 reuses the committed fronts and runs no search
   (that is the check of §5.5).

2. Fetch the data (§5.3), unless the chain of step 3 is used, which does it.

3. Run the chain for Phases 2 to 22, 24, 26 to 42, 44 and 45. `replication\run_all.cmd` (Windows) or `bash replication/run_all.sh` runs the
   steps below and those of the following steps in order with one process per step, about 62 hours for Phases 2 to 10,
   up to about 95 more for Phase 11, about 28 more for Phase 12, about 11 more for Phase 13, about 7 more for Phase 14, about 3.6 more for Phase 15, about 4.3 more for Phase 16, about 34 more for Phase 17, about 30 more for Phase 18 with 3 workers, about 32 worker-hours more for Phase 19, about 12 more for Phase 20, about 6 more for Phase 21, under one more for Phase 22, about 37 more for Phase 24 with 2 workers, about 1.2 more for the laws of Phase 26, about 75 more for its run and analysis (74.4 for the run, the first 22.2 with 3 workers and the other 52.2 with 4), about 11.3 more for Phase 27 with 4 workers, about 14.5 more for Phase 28 with 1 worker, about 1.7 more for Phase 29 with 3 workers, about 21.8 more for Phase 30 with 3 workers, about 8.7 more for Phase 31 with 3 workers, 95 seconds more for Phase 32, about 1.0 more for Phase 33 with 2 workers, about 25.2 more for Phase 34 with 3 workers, about 25 minutes more for Phase 35 with 2 workers, 7,450 seconds with 2 workers and 1,402 with one for the two long steps of Phase 36 with about 5.8 and 4.2 worker-hours for its procedure built on the control function, and about 30.7 more for Phase 37 with 3 workers, with about 4 minutes for its check at n = 32,000 and under half a minute for the results by signal-to-noise and the tables of the development, about 47.7 more for Phase 38 with 3 workers, about 12.3 of them with the laptop in hibernation or standby, and about 1.1 more for Phase 39 with 3 workers, about 11 more in one process and 18 worker-hours more for Phase 40, about 25.4 more for Phase 41, about 41.5 more for Phase 42 and about 6 for its applications, about 72 more for Phase 44 and about 3.2 more for Phase 45, each with three workers (§3.3), writing logs to `experiments/phase4/logs/`. The steps of Phases 18 to 22, 24 and 26 to 39 were added to the two drivers after those phases were specified (after they were written, for Phases 32, 33, 35 and 36, which have no specification), in the order of steps 14 to 33 below; the drivers were not executed with them:

   ```
   python experiments/fetch_data.py
   python experiments/phase2.py --part main                 # then --part sensitivity; selects with OLD_RULE
   python experiments/phase2_report.py
   python experiments/phase3.py                             # selects with OLD_RULE
   python experiments/phase3_report.py
   python experiments/phase4.py --grid breadth nscale nomax cf
   python experiments/phase4.py --grid headline
   python experiments/phase4_analysis.py --workers 8                 # 3 h 22 min
   python experiments/phase4_analysis.py --separation --workers 8    # about 25 min
   python experiments/phase4_report.py
   python experiments/phase5_inference.py --workers 8                # 5 min
   python experiments/phase5_split.py --workers 8                    # 4 min
   python experiments/phase5_identification.py --workers 8           # 41 min
   python experiments/phase5_discrete.py
   python experiments/phase5_report.py
   python experiments/phase6_simulated.py --part search              # then --part analyze --workers 8 (38 min), --part report
   python experiments/phase6_ak.py                                   # 19 min
   python experiments/phase6_engel.py --data data/engel95.csv        # about 23 min
   python experiments/phase6_engel.py --synthetic                    # about 4 min
   python experiments/phase7_budget.py --part search                 # then --part analyze --workers 8 (3 h 8 min), --part report
   ```

   Each step is the command that produced the committed results; the chain as a whole was assembled for this guide
   and was not run end to end in one invocation.

4. Phase 8 is the last part of the chain (it reads the Phase 4 fronts and `phase4/analysis.jsonl`). To run it on
   its own:

   ```
   python experiments/phase8_commonscale.py --workers 8              # 1 h 46 min; resumable
   python experiments/phase8_commonscale.py --report                 # writes phase8/summary.md
   python experiments/phase8_hetero.py --part search                 # 3 h 3 min; seeds 0-29 of the 12 cells
   python experiments/phase8_hetero.py --part analyze --workers 8    # 37 min
   python experiments/phase8_hetero.py --part report                 # writes phase8/hetero.md
   python experiments/phase8_sandwich.py                             # 1 min; writes phase8/sandwich.jsonl and sandwich.md
   ```

5. Phase 9 reads the Phase 4 breadth fronts and adds its own searches. To run it on its own:

   ```
   python experiments/phase9.py --part search                        # 930 searches; about 4 h in two shards, see §3.3
   python experiments/phase9.py --part analyze --workers 8           # 1,560 analyses; about 5 h
   python experiments/phase9.py --part report                        # writes phase9/summary.md
   ```

   The committed records were produced with `--shard 0 --of 2` and `--shard 1 --of 2` in two processes, which is why
   each grid has two files (`runs-main-0.jsonl`, `runs-main-1.jsonl`, …); one process writes the same runs to the
   `-0` file. The seeds, and therefore the data and the searches' random streams, do not depend on the sharding.

6. Phase 10 reads only its two data files:

   ```
   python experiments/phase10_enigh.py                               # 24 runs; about 2 h 20 min
   python experiments/phase10_enigh.py --holdout                     # 8 runs on half of the sampling units; 37 min
   python experiments/phase10_oj.py --part run --specs promo cross   # 22 runs; about 40 min
   python experiments/phase10_oj.py --part independence              # 2 min; needs runs.jsonl
   python experiments/phase10_oj.py --part report                    # writes phase10/summary.md
   ```

   The split of the hold-out check is `numpy.random.default_rng(0)` applied to the sorted identifiers of the sampling
   units, so it is the same on every machine; the searches are subject to §3.4 like all others.

7. Phase 11 reads the saved searches of Phases 9 and 10 and the two data files of Phase 10, so it comes last:

   ```
   python experiments/phase11_checks.py --part figure critical holdout bic bic_verdicts bic_ar optimizer optimizer_set
   python experiments/phase11_checks.py --part optimizer_set --runs 64   # more starts for the near-critical candidates
   python experiments/phase11_checks.py --part optimizer_set --runs 16
   python experiments/phase11_checks.py --part report                # writes phase11/checks.md, checks.json
   python experiments/phase11_arms.py --part compute --workers 3     # 1,560 saved runs; about 5 h
   python experiments/phase11_arms.py --part report                  # writes phase11/arms.md; prints "all checks passed"
   python experiments/phase11_calibrated.py --part A                 # 1,500 replications, tests only; about 29 h in one process
   python experiments/phase11_calibrated.py --part B                 # 60 runs of the whole method; about 25 h in one process
   python experiments/phase11_calibrated.py --report                 # writes phase11/calibrated.md
   python experiments/phase11_rerun.py --part p2 p3                  # 200 + 300 units with both selection rules; about 31 h in one process
   python experiments/phase11_rerun_report.py                        # writes phase11/rerun.md
   python experiments/phase11_oj.py --part run                       # 22 runs with the searches saved; about 40 min
   python experiments/phase11_oj.py --part report                    # writes phase11/oj.md; needs phase10/runs.jsonl
   ```

   The committed records were produced in shards, each a process of its own: part A with `--shard 0 --of 3`, `1` and
   `2` (one planted law per shard, since the laws alternate), part B with `--shard 0 --of 2` and `1`, the rerun with
   `--part p2 p3 --shard 0 --of 2` and `1` and `PYTHON_JULIACALL_THREADS=4`; hence `rerun-p2-0.jsonl`, `rerun-p2-1.jsonl`
   and so on, while the two parts of the calibrated simulation append to one file each whatever the sharding. The
   replications of the calibrated simulation are bootstrap draws with numpy seed 1000 + r, the same on every machine,
   and part A has no search: its statistics reproduce up to the optimizer's tolerance. Part B and the rerun contain
   searches and are subject to §3.4. In the committed records of the checks, the ENIGH runs of `bic` were shared
   between two processes (`--runs`, which is why `parts/bic_enigh_extra.json` exists) and the 64-start pass of
   `optimizer_set` was completed for one of its two candidates, the other being redone with `--runs 16 near`;
   `checks.md` says so where it reports them.


   On Windows a job that must outlive the terminal is started detached:

   ```
   powershell -Command "Start-Process cmd.exe -ArgumentList '/c','replication\run_all.cmd' -WindowStyle Hidden"
   ```

   On POSIX: `nohup bash replication/run_all.sh &`. To halve the wall time, run Phases 3 and 4 as two shards in two
   terminals, each with `PYTHON_JULIACALL_THREADS=4`:

   ```
   python experiments/phase3.py --shard 0 --of 2        # and --shard 1 --of 2
   python experiments/phase4.py --grid breadth nscale nomax cf --shard 0 --of 2     # and --shard 1 --of 2
   ```

   then continue with `phase3_report.py`, `phase4.py --grid headline` and the rest of the chain. Any interrupted
   step is resumed by running the same command again.

8. Phase 12, the confirmatory evaluation, comes last: its application steps read the searches saved by Phases 6, 10
   and 11. The first four commands are the evaluation itself; of the whole list only `--part search` and
   `phase12_ak.py` run searches, and everything else is deterministic given the saved records (§3.4).

   ```
   python experiments/phase12.py --part laws                         # the twelve random laws -> phase12/laws.json; deterministic (seed 20261206)
   python experiments/phase12.py --part search                       # SEARCH: 748 runs, a plain and a distilled search each; about 4 h 40 min
   python experiments/phase12.py --part compute --workers 3          # six candidate sets on each saved search; 13.9 h summed over the runs
   python experiments/phase12.py --part report                       # writes phase12/summary.md
   python experiments/phase12_inference.py --workers 3               # the selected formula on an independent sample; minutes
   python experiments/phase12_inference.py --report                  # writes phase12/inference.md
   python experiments/phase12_oracle.py                              # about 2 min; writes phase12/oracle.md
   python experiments/phase12_enigh.py                               # 7 variants on the saved ENIGH candidates; 1 h 18 min
   python experiments/phase12_apps.py --part run --workers 5         # 137 tasks on the saved searches; 1 h 41 min with 5 workers
   python experiments/phase12_apps.py --part report                  # writes phase12/apps.md
   python experiments/phase12_ak.py                                  # SEARCH: one plain search (2.9 min), then selection and report; 12 min
   python experiments/phase11_checks.py --part figure                # the ENIGH figure again, now with the method's selection
   python experiments/phase12_tables.py                              # the marked table rows of the first evaluation and phase12/facts.json
   ```

   The committed records were produced in this order, with two differences. `--part compute` was started with the
   first 295 searches while the others were still running and finished in a second invocation with 6 workers, and
   `phase12_inference.py` was run with 6 workers; the rows do not depend on the number of workers. And the files
   that fix the evaluation were committed before the results they govern: `phase12.py` and `phase12/laws.json`
   before the first search (commit `9d98edd`), `phase12_report.py` (`12ce131`), `phase12/DECISION.md` (`4d5e124`)
   and `phase12_inference.py` (`2e71568`) while the searches ran; the records of the searches were committed after
   all four (`fa91b8f`), and `git log --date=iso` on each file shows the order. `phase12_oracle.py`,
   `phase12_tables.py`, `phase12_apps.py` and `phase12_ak.py` were written after the results. A rerun cannot
   reproduce that order, only the computations; `DECISION.md` is not a result, and `clear_results.py` leaves it in
   place. `phase12_tables.py` edits a source file of the record: after a rerun of the searches the table rows change
   with the new fronts, and `git diff paper/sections/confirmatory.tex paper/sections/supp-first.tex` shows by how much.

9. Phase 13 reads the records of Phase 12 (`phase12/arms.jsonl`, `runs.jsonl`, `laws.json`) and draws the samples
   again from the seeds. Only `phase13_reruns.py` runs searches.

   ```
   python experiments/phase13_decomp.py                              # seconds; writes phase13/decomp.md (the record supplement's Table S13)
   python experiments/phase13_band.py --workers 3                    # the band at the cross-validated J; about a minute
   python experiments/phase13_band.py --variant Jplus2 --workers 2   # J = min(J_cv + 2, 10); about a minute
   python experiments/phase13_band.py --variant J10 --workers 2      # J = 10; about a minute
   python experiments/phase13_band.py --report                       # writes phase13/band.md (the record supplement's Table S16)
   python experiments/phase13_untrimmed.py --workers 2               # 688 reports again; 51 min
   python experiments/phase13_untrimmed.py --report                  # writes phase13/untrimmed.md
   python experiments/phase13_selfcheck.py --workers 2               # three fits of the selected form in 688 runs; minutes
   python experiments/phase13_selfcheck.py --report                  # writes phase13/selfcheck.md
   python experiments/phase13_poolreport.py --workers 2              # 688 reports for the pool; about 1 h 50 min
   python experiments/phase13_poolreport.py --report                 # writes phase13/poolreport.md
   python experiments/phase13_plainsr.py                             # about 2 min; writes phase13/plainsr.jsonl and plainsr.md (the record supplement's Table S11)
   python experiments/phase13_formulaband.py --workers 2             # 688 bands from the formula confidence set; about 1 h
   python experiments/phase13_formulaband.py --report                # writes phase13/formulaband.md (the record supplement's Table S17)
   python experiments/phase13_weight.py                              # seconds; writes phase13/weight.md
   python experiments/phase13_reruns.py --workers 2                  # SEARCH: 152 runs x 3 repetitions, each scored as the method; 3.2 h
   python experiments/phase13_reruns.py --report                     # writes phase13/reruns.md
   python experiments/phase13_fullset.py --workers 2                 # the whole accepted set in 688 runs; 1 h 38 min
   python experiments/phase13_fullset.py --report                    # writes phase13/fullset.md (the record supplement's Table S12, `tab:conf-threshold`, is its §2b)
   python experiments/phase13_conditions.py --part conditions --workers 2   # weight, poles, oracle starts; 2.3 min
   python experiments/phase13_conditions.py --part unguarded --workers 2    # 688 reports without the guards; 1 h 1 min
   python experiments/phase13_conditions.py --report                 # writes phase13/conditions.md
   python experiments/phase13_guards.py                              # after --part unguarded; about 10 min; writes phase13/guards.md
   python experiments/phase13_union.py --workers 2                   # after phase13_reruns.py: its four fronts pooled; about 1 h 10 min
   python experiments/phase13_union.py --report                      # writes phase13/union.md
   ```

   The last eight commands run no search. `phase13_guards.py` reads `phase13/unguarded.jsonl`, and
   `phase13_union.py` reads the fronts of `phase13/reruns.jsonl`, so each comes after the step that writes its input;
   after a rerun of the repeated searches the pooled candidates are those of the new fronts.

   Three checks can be run first and write nothing: `phase13_band.py --check 6` (the error of the sieve curve of 6
   runs against the stored one), `phase13_untrimmed.py --check 5` (the report of 5 runs against the saved one) and
   `phase13_reruns.py --check` (given the front of Phase 12, the scoring reproduces the saved selection and report on
   three runs); `phase13_reruns.py --count` prints the size of the subset, 152. The five scripts `phase13_selfcheck.py`,
   `phase13_poolreport.py`, `phase13_plainsr.py`, `phase13_formulaband.py` and `phase13_weight.py` have no `--check`:
   the first stores the S statistic of Phase 12 next to its own and reports their largest difference (zero), the
   last reports that its recount at w = 0.5 gives the stored selection in every run, and `--limit N` on the three
   with workers computes N runs for timing (remove the output file afterwards, or let the full run resume from it).
   `phase13_fullset.py`, `phase13_conditions.py`, `phase13_guards.py` and `phase13_union.py` have no `--check`
   either; all but `phase13_guards.py`, which has no options, take `--limit N` too.
   The rows of the record supplement's Tables S11 and S13 are copied from `plainsr.md` and `decomp.md` into
   `paper/sections/supp-first.tex` by hand, and so are the rows of its Table S12, the table of thresholds
   (`tab:conf-threshold`), from §2b of `fullset.md`. The rows of the two tables of the bands, Tables S16 and S17
   of the record supplement, are copied from `band.md` and `formulaband.md` into `paper/sections/supp-bands.tex` by hand;
   the record keeps paragraphs that summarize these analyses in `confirmatory.tex`. The numbers of the other Phase 13
   files that the text quotes are copied by hand too; no script writes them there.

10. Phase 14, the second evaluation (README §12.13). It needs Julia: every run is a new search.

   ```
   python experiments/phase14.py --part laws                         # the 41 laws -> phase14/laws.json; seeded (20261207, 20261208); 27 min with its 4 workers
   python experiments/phase14.py --part count                        # prints 708 {'out': 528, 'new': 180}; writes nothing
   python experiments/phase14.py --part run --workers 3              # SEARCH: 708 runs, one plain search each, scored as the method; 5.0 h with 3 workers
   python experiments/phase14.py --part analyse --workers 3          # the other estimates, the fresh sample, the derivative, the bands; 1 h 12 min
   python experiments/phase14.py --part report                       # writes phase14/summary.md
   python experiments/phase14_tables.py                              # seconds; writes paper/sections/second-laws.tex and second-newlaws.tex
   ```

   `--part laws` stops with "the laws are drawn once" if `phase14/laws.json` is in place, so it runs only after
   `clear_results.py` has removed the file; the draw is seeded and is expected to give the committed file (§3.4).
   The two files that fix the evaluation, `phase14.py` and `phase14/laws.json`, were committed and pushed before the
   first search (commit `a5fb469`), and `git log --date=iso` on each shows the order; a rerun cannot reproduce that
   order, only the computations. `--part run` is resumable and interleaves the searches with their scoring.
   `--trial` runs every 61st run of the design on seeds of 900 and above, which the design does not use, and writes
   to `experiments/phase14/trial/` (git-ignored); it was used to test the script, and its records are not results.
   `phase14_tables.py` writes two source files of the record from `laws.json` alone, so they do not change with the
   searches.

11. Phase 15, the third evaluation (README §12.14). Its run step needs Julia: every run is a new search. The other
   steps do not.

   ```
   python experiments/phase15.py --part laws                         # the 12 laws -> phase15/laws.json; seeded (20261215); seconds
   python experiments/phase15.py --part count                        # prints 512 {'out': 384, 'in': 128}; writes nothing
   python experiments/phase15.py --part run --workers 3              # SEARCH: 512 runs, one plain search each, scored as the method; 3 h 34 min with 3 workers
   python experiments/phase15.py --part analyse --workers 3          # the reduced-form check, the errors of the method and of the sieve; no search; 14 s
   python experiments/phase15.py --part report                       # seconds; writes phase15/summary.md
   python experiments/phase15_tables.py                              # seconds; writes paper/sections/third-laws.tex and third-results.tex
   python experiments/phase15_exploration.py --workers 3             # no search; 57 s; writes phase15/exploration.jsonl and exploration.md
   python experiments/phase15_enigh.py                               # no search; 28 s; writes phase15/enigh_check.json and enigh_check.md
   ```

   `--part laws` stops with "the laws are written once" if `phase15/laws.json` is in place, so it runs only after
   `clear_results.py` has removed the file; the draw is seeded and is expected to give the committed file (§3.4).
   The three files that fix the evaluation, `phase15.py`, `phase15/laws.json` and `src/symiv/reduced_form.py`, were
   committed and pushed before the first search (commit `a31acce`, 2026-12-07), and the records and the report were
   committed in `064c39c`; `git log --date=iso` on each file shows the order, which a rerun cannot reproduce.
   `--part run` is resumable, skips the runs already scored and interleaves the searches with their scoring.
   `--trial` runs every 43rd run of the design on seeds of 900 and above, which the design does not use, and writes
   to `experiments/phase15/trial/` (git-ignored); it was used to test the script, and its records are not results.

   A known issue of the run step. On the original run, after the last of the 512 runs was written (`[512/512]` in
   the log, 12,850 s after the start), the process did not exit: one worker process of the pool did not stop. The
   worker was stopped by hand, the script then printed "run done", and all 512 records of `runs.jsonl` and
   `arms.jsonl` were complete. If this happens, stop the idle worker process (or the script) once the log shows
   `[512/512]` and continue with `--part analyse`; nothing is lost, since every record is written and flushed as
   its run finishes, and a second invocation of `--part run` finds nothing to do. In the chain of `run_all` the
   step `phase15-run` would wait in the same way, and the chain goes on once the worker is stopped.

   The last two commands are not part of the pre-specified evaluation. `phase15_exploration.py` recomputes the
   exploration on which the check, its spline dimensions and the threshold were chosen: it reads
   `phase12/arms.jsonl` and `phase14/arms.jsonl`, so it comes after steps 8 and 10, and after a rerun of those
   searches its counts change with the new selections. `phase15_enigh.py` reads `data/enigh2022.csv` and
   `phase12/apps_enigh.jsonl`, so it comes after `phase12_apps.py`. `phase15_tables.py` writes two source files of
   the record, the table of the laws from `laws.json` and the table of the results from `analysis.jsonl`; the second
   changes with the searches.

12. Phase 16, the fourth evaluation (README §12.15). Its run step needs Julia: every run is a new search. The other
   steps do not. It draws no laws: it reads `phase15/laws.json`, so it comes after the first command of step 11.

   ```
   python experiments/phase16.py --part count                        # prints 384 {'out': 288, 'in': 96} and 96 per cell; writes nothing
   python experiments/phase16.py --part run --workers 3              # SEARCH: 384 runs, one plain search each, scored as the method; 4 h 18 min with 3 workers
   python experiments/phase16.py --part analyse --workers 3          # the reduced-form check, the errors of the method and of the sieve; no search; 47 s
   python experiments/phase16.py --part report                       # seconds; writes phase16/summary.md
   python experiments/phase16_tables.py                              # seconds; writes paper/sections/fourth-results.tex
   ```

   The file that fixes the evaluation, `phase16.py`, was committed and pushed before the first search (commit
   `50135b9`, 2026-12-08), and the records and the report were committed in `8288f32`; `git log --date=iso` on each
   file shows the order, which a rerun cannot reproduce. The laws (`phase15/laws.json`) and the check
   (`src/symiv/reduced_form.py`) are those committed for Phase 15 and were not changed. `--part run` is resumable,
   skips the runs already scored and interleaves the searches with their scoring; on the original run it took
   4 h 18 min (15,467 s from the start to the last record) with 3 workers on a machine in use by another job.
   `--trial` runs every 47th run of the design on seeds of 900 and above, which the design does not use, and writes
   to `experiments/phase16/trial/` (git-ignored); it was used to test the script, and its records are not results.

   The issue of the run step of Phase 15 does not apply. `phase16.py` does not wait for the pool at the end of
   `--part run` and `--part analyse`: once every record is written it prints "run done" or "analysis done", stops
   its worker processes and exits (the function `finish`), so the script returns and the chain of `run_all` goes
   on without intervention. On the original run the log has "run done" at 13:49:06 and the analysis, launched by the
   same chain of commands, began at 13:49:15.
   `phase16_tables.py` writes one source file of the record, the rows of the table of the results, from
   `analysis.jsonl`; it changes with the searches.

13. Phase 17, the fifth evaluation (README §12.16), with its three companion studies. Its run step and the search
   step of the ENIGH study need Julia; the other steps do not.

   ```
   python experiments/phase17.py --part laws                         # the 32 laws -> phase17/laws.json; seeded (20261220); seconds
   python experiments/phase17.py --part count                        # prints the design; writes nothing
   python experiments/phase17.py --part run --workers 3              # SEARCH: 1,420 runs, a plain search each and a distilled one in 320, scored; 15.0 h with 3 workers
   python experiments/phase17.py --part analyse --workers 3          # the check, four baselines, the other candidate sets, the whole-set verdict; no search; 8 h 23 min
   python experiments/phase17.py --part report                       # seconds; writes phase17/summary.md
   python experiments/phase17_size.py --part run --workers 1         # no search; 16,000 samples; 8 h 23 min with 1 worker; writes phase17/size.jsonl
   python experiments/phase17_size.py --part report                  # seconds; writes phase17/size.md
   python experiments/phase17_sensitivity.py --part run --workers 3  # no search; 2,560 scorings of the fronts of phase17/runs.jsonl; 1 h 30 min
   python experiments/phase17_sensitivity.py --part report           # under a minute; writes phase17/sensitivity.md
   python experiments/phase17_enigh.py --part search                 # SEARCH: 3 plain searches on data/enigh2022.csv; 4 min
   python experiments/phase17_enigh.py --part analyse                # no search; 8 cells with 200 bootstrap replications each; 33 min
   python experiments/phase17_enigh.py --part report                 # seconds; writes phase17/enigh_use.md
   python experiments/phase17_tables.py                              # seconds; writes paper/sections/fifth-*.tex (eight files)
   ```

   `--part laws` stops with "the laws are drawn once" if `phase17/laws.json` is in place, so it runs only after
   `clear_results.py` has removed the file; the draw is seeded and is expected to give the committed file (§3.4).
   The files that fix the evaluation and its two pre-specified companions, `phase17.py`, `phase17/laws.json`,
   `phase17_size.py` and `phase17_sensitivity.py`, were committed and pushed before the first search (commit
   `eac0cc4`, 2026-12-08 at 16:00:09; the log of the run step begins at 16:01:03), and the records and the report
   of the evaluation and of the size study were committed in `1d284eb`; `git log --date=iso` on each file shows the
   order, which a rerun cannot reproduce. The check (`src/symiv/reduced_form.py`) is the file committed for Phase
   15 and was not changed. `--part run` is resumable, skips the runs already scored and interleaves the searches
   with their scoring. `--trial` runs every 97th run of the design on seeds of 900 and above, which the design does
   not use, and writes to `experiments/phase17/trial/` (git-ignored); it was used to test the script, and its
   records are not results. As `phase16.py`, the script stops its worker processes itself at the end of `--part
   run` and `--part analyse`, so the chain of `run_all` goes on without intervention.
   The size study reads no record and can run at any point of the chain; on the original run it ran beside the
   searches, with one worker. The sensitivity study reads the fronts of `phase17/runs.jsonl` and comes after the
   run step; after a rerun of the searches its rows change with the new fronts. Neither runs a search, and both
   were fixed in commit `eac0cc4`; the sensitivity study has no expectation and is a description.
   The three ENIGH commands are not part of the pre-specified evaluation. They read `data/enigh2022.csv`,
   `phase10/enigh.json` (the saved front of all households) and `phase12/apps_enigh.jsonl` (the saved selection,
   which the unweighted run on all households must reproduce: the section "Samples" of `enigh_use.md` states the
   comparison), so they come after `phase10_enigh.py` and `phase12_apps.py`. After a rerun of the Phase 10 searches
   the front of all households is another one, and the comparison is with the selection of that rerun.
   `phase17_tables.py` writes eight source files of the record from `laws.json`, `analysis.jsonl`, `size.md`,
   `sensitivity.md` and `enigh_use.md`, so it comes last; all but the table of the laws and the table of the size
   study change with the searches.

14. Phase 18, the sixth evaluation (README §12.17). Its run step needs Julia; the other steps do not.

   ```
   python experiments/phase18.py --part laws                         # the 28 drawn laws -> phase18/laws.json; seeded (20261222, 20261223); 73 min with 3 workers by the docstring
   python experiments/phase18.py --part count                        # prints the design; writes nothing
   python experiments/phase18.py --part run --workers 3              # SEARCH: 512 samples, 2,560 searches, 5,056 candidate sets scored; 28.0 h with 3 workers
   python experiments/phase18.py --part analyse --workers 3          # six baselines, every selection, the whole-set verdict; no search; 68 min
   python experiments/phase18.py --part report                       # time not recorded; writes phase18/summary.md
   python experiments/phase18_expectations.py --part stable          # no search; the stable check on 512 samples; 74 s; writes phase18/stable_check.jsonl
   python experiments/phase18_expectations.py --part report          # time not recorded; writes phase18/expectations.md
   python experiments/phase18_byseed.py                              # time not recorded; writes phase18/byseed.md
   ```

   `--part count` prints `512 samples: 32 laws x 4 cells x 4 seeds`, the samples by class (`{'out': 320, 'in':
   192}`) and by cell (128 each), the searches by name with their total, 2560, and `candidate sets scored: 5056`.
   `--part laws` stops with "the laws are drawn once" if `phase18/laws.json` is in place, so it runs only after
   `clear_results.py` has removed the file; the draw is seeded and is expected to give the committed file (§3.4).
   It imports `phase12.py`, `phase14.py` and `phase17.py` and reads their `laws.json`, so that a drawn law does
   not repeat the form of an earlier random law: it comes after the `--part laws` steps of those phases.
   `phase18.py` and `phase18/laws.json` were committed and pushed before the first search (commit `fe06032`,
   2026-12-09 at 20:27:27; the log of the run step begins at 20:27:52), and the records, the summary and the
   scoring of the expectations were committed in `5b3415b`; `git log --date=iso` on each file shows the order,
   which a rerun cannot reproduce. `--part run` is resumable, skips the samples already scored and interleaves the
   searches with their scoring; `--trial` runs three samples of seed 900 and writes to `experiments/phase18/trial/`,
   whose committed records are not results. The script stops its worker processes itself at the end of `--part
   run` and `--part analyse`. The report compares the hybrids and prints the bootstrap intervals over laws.
   `phase18_expectations.py --part report` reads `summary.md`, the three records and `stable_check.jsonl`, and looks
   up the commit of the specification in the git history, so it comes after the report and after `--part stable`;
   it needs the repository to be a git checkout. `phase18_byseed.py` also reads `arms.jsonl` of Phases 12 and 14 to
   17. The trial of the baselines (`phase18_baselines_trial.py`) is not a step of the replication.

15. Phase 19, the numerical audits (README §12.18). No step needs Julia. All four run steps read
   `phase17/arms.jsonl` and `phase17/analysis.jsonl`, except the size and power study, which reads no record and
   can run at any point.

   ```
   python experiments/phase19_stat.py --part sets --workers 3        # no search; 216 saved runs under three statistics; 1 h 1 min
   python experiments/phase19_stat.py --part size --workers 3        # no search; 4,800 new samples; 5 h 17 min, 10.56 worker-hours
   python experiments/phase19_stat.py --part report                  # writes phase19/stat.md
   python experiments/phase19_fullset.py --part run --workers 3      # no search; 216 saved runs; 3 h 34 min, 3.56 worker-hours
   python experiments/phase19_fullset.py --part report               # writes phase19/fullset.md
   python experiments/phase19_audit.py --part count                  # prints "216 runs" by cell (72 each) and "candidates of set (c): 4308"
   python experiments/phase19_audit.py --part run --workers 3        # no search; 7 h 58 min, 15.89 worker-hours
   python experiments/phase19_audit.py --part report                 # writes phase19/audit.md
   ```

   The number of workers of the original runs is not in their logs; `--workers 3` is the example of each docstring
   and the default. The times of the reports were not recorded. The 216 runs are those of Phase 17 in the cells
   `strong`, `het` and `D8` with seeds 500 and 501, first search; after a rerun of the searches of Phase 17 they
   are other fronts, and the counts of the three summaries change with them. The second part of `phase19_stat.py`
   is seeded and reads nothing, so its rows are expected to come out as committed.

16. Phase 20, the robustness of the applications (README §12.19). The two search steps need Julia. Every step but
   those on the Angrist–Krueger and orange-juice data reads `data/enigh2022.csv`; the ENIGH steps read the fronts
   of `phase17/enigh_use.json`, so they come after `phase17_enigh.py`, and the others read records of Phases 4, 5,
   11 and 12.

   ```
   python experiments/phase20_weighted.py --part search                        # SEARCH: one weighted search; 385 s
   python experiments/phase20_weighted.py --part run --only analyse boot:UW    # four analyses and the two bootstraps of the cell UW; about 40 min summed
   python experiments/phase20_stability.py --part search                       # SEARCH: five searches; 8 min
   python experiments/phase20_stability.py --part run                          # five analyses, the pooled set, the comparison; 57 min summed
   python experiments/phase20_exclusion.py --part run                          # 17 units; 117 min
   python experiments/phase20_exclusion.py --part quad --only lin:-1 lin:-2 sq:+1 sq:+2     # 4 units; 306 s
   python experiments/phase20_uncertainty.py --part run                        # 64 units; 5.9 h summed, with five trial units
   python experiments/phase20_rank.py --part run                               # 66 units; 24.5 min
   python experiments/phase20_oj.py --part run                                 # 110 units; 87 min
   python experiments/phase20_oj.py --part audit                               # 20 units; 216 s
   python experiments/phase20_domain.py --part run                             # 420 formulas; seconds
   python experiments/phase20_weighted.py --part report                        # then the same for stability, exclusion, uncertainty, rank, domain and oj
   python experiments/phase20_figure.py --part figure                          # writes paper/figures/enigh_food_forms.pdf and phase20/figure.json
   python experiments/phase20_figure.py --part report                          # writes phase20/figure.md
   ```

   The order matters in four places. `phase20_uncertainty.py` reads the pooled set of `stability.jsonl`.
   `phase20_domain.py` reads the records of the weighted, stability, exclusion and orange-juice steps when they
   exist and checks fewer formulas when they do not, so it comes after them. The report of `phase20_oj.py` reads
   `domain.jsonl`. `phase20_figure.py` reads `stability.jsonl` and `weighted.jsonl`. The two `--only` arguments
   reproduce what is in the committed records: without it, `phase20_weighted.py --part run` bootstraps all four
   cells (eight bootstraps of about 14 minutes each, of which the summary uses those of `UW`), and
   `phase20_exclusion.py --part quad` computes all 17 units, of which the summary uses four. The committed
   `weighted.jsonl` and `uncertainty.jsonl` also hold trial units with fewer bootstrap replications (two and five
   rows, with `B6`, `B10`, `B3` or `B100` in the unit's name), which the commands above do not produce and the
   summaries do not use. The numbers of workers of the original runs and their wall times are not in the records;
   each script accepts `--workers`. All of Phase 20 is not pre-specified.

17. Phase 21, the re-analysis of the five evaluations (README §12.20). No step needs Julia. It reads `arms.jsonl`
   and `analysis.jsonl` of Phases 12 and 14 to 17 and `phase15/exploration.jsonl`.

   ```
   python experiments/phase21_reanalysis.py --part metrics --workers 3      # no search; 3,552 runs; 335 s
   python experiments/phase21_reanalysis.py --part tplreport --workers 3    # no search; 3,552 runs; 5 h 37 min
   python experiments/phase21_reanalysis.py --part report                   # writes phase21/summary.md and bylaw.md
   python experiments/phase21_chronology.py                                 # writes phase21/chronology.md
   ```

   `--part check` is not in the chain: it asserts the headline counts of the record (505 of 688 and the others) on
   the records, which holds for the committed records (§5.5) and fails by construction after a rerun of the
   searches. `phase21_chronology.py` reads the git history and the logs `logs/phaseNN_run.log` at the repository
   root, which are git-ignored and which the chain does not write (its logs go to `experiments/phase4/logs/`): in
   a rerun it writes "log not found" where the committed file quotes the first and last lines of a log, and its
   commit dates are those of the original work. The number of workers of the original runs is not in the log.

18. Phase 22, the stable reduced-form check (README §12.21), and the two steps of Phase 18 that use it. No step
   needs Julia. It reads the records of Phases 15, 16, 17, 20 and 21, so it comes after them.

   ```
   python experiments/phase22_checks/defect_a_cf_deviation.py --part run --budget 100000    # 1,420 runs of Phase 17; 15 min; writes defect_a_rows_v2.jsonl
   python experiments/phase22_checks/defect_b_ar_pinv.py --part p13                         # 22 rows; then --part size (32 rows) and --part p17 (16 rows within the default budget)
   python experiments/phase22_stable.py --part count                                        # prints the groups; writes nothing
   python experiments/phase22_stable.py --part run --budget 100000                          # 9,911 computations; 22 min summed; one process
   python experiments/phase22_stable.py --part report                                       # writes phase22_checks/stable.md
   ```

   With their default budgets (480 s, and 420 s for `defect_b_ar_pinv.py`) the run steps stop before they finish
   and are launched again until nothing is left; the original records were made that way (two invocations for
   `defect_a_cf_deviation.py`, 720 and 700 rows), and the commands above pass a budget that one invocation does
   not reach. `defect_b_ar_pinv.py` is run by hand and is not a step of `run_all`: its `--part p17` was stopped by
   its budget at 16 rows, so with a larger budget it writes more rows than the committed file, and it appends to
   `defect_b_p17.jsonl` at each invocation without looking at what is there. `phase22_stable.py --part report` reads `defect_a_rows_v2.jsonl`.
   The two steps `phase18_expectations.py --part stable` and `--part report` of step 14 do for Phase 18 what this
   step does for the earlier phases; they depend on Phase 18 alone.

19. Phase 24, the replication of the sixth evaluation with independent draws (README §12.22). Its run step needs
   Julia; the other steps do not. It reads `phase18/laws.json` and, through the imports of `phase18.py`, the
   `laws.json` of Phases 12, 14 and 17, so it comes after the `--part laws` steps of those phases; it reads no other
   record of an earlier phase.

   ```
   python experiments/phase24.py --part count                    # prints the design; writes nothing
   python experiments/phase24.py --part check                    # no search; the derived seeds and the 2,304 samples compared -> phase24/draws_check.md
   python experiments/phase24.py --part run --workers 2          # SEARCH: 1,152 samples, 3,456 searches, 5,040 candidate sets scored; 36.6 h with 2 workers
   python experiments/phase24.py --part analyse --workers 2      # five baselines, every selection, the elasticity, the stable check; no search; 34 min
   python experiments/phase24.py --part report                   # writes phase24/summary.md
   python experiments/phase24.py --part expectations             # writes phase24/expectations.md
   python experiments/phase24.py --part known                    # optional: the same scoring on the records of Phase 18, printed; writes nothing
   ```

   `--part count` prints `1152 samples: 32 laws x 3 cells x 12 seed indices`, the samples by class (`{'out': 720,
   'in': 432}`) and by cell (384 each), `searches: 3456  candidate sets scored: 5040`, and the number of derived
   seeds (5,760, all distinct) with their range. `--part check` raises "THE CHECK OF THE DRAWS FAILED" if two
   derived seeds coincide or two samples share an array, and the committed file records that it passed.
   `phase24.py` and `phase24/draws_check.md` were committed and pushed before the first search (commit `7276efb`,
   2026-12-11 at 08:40:03, pushed at 08:40:09; the log of the run step begins at 08:40:46), and the records, the summary and the scoring
   of the expectations were committed in `abeb44d`; a rerun cannot reproduce that order. `--part run` is resumable,
   skips the samples already scored, searches again a search that failed, and interleaves the searches with their
   scoring; the original run was interrupted twice and resumed in this way (§3.3). `--trial` runs three samples on
   seed indices of 1,990,000 and above and writes to `experiments/phase24/trial/`, whose committed records are not
   results. The script stops its worker processes itself at the end of `--part run` and `--part analyse`. `--part
   known` reads `phase18/analysis.jsonl` and `phase18/stable_check.jsonl` and is not a step of the chain.

20. Phase 26, the evaluation over the number of regressors and the sample size (README §12.23). Its run step needs
   Julia; the other steps do not. `--part laws` reads `phase18/laws.json` and `phase25/trial/random_laws.json` (to
   avoid the forms of random laws used before) and no other record of an earlier phase; the other parts read only the
   records of Phase 26.

   ```
   python experiments/phase26.py --part laws                     # draws the 27 laws -> phase26/laws.json; 70.5 min; refuses if the file exists
   python experiments/phase26.py --part count                    # prints the design; writes nothing
   python experiments/phase26.py --part check                    # no search; seeds and the 3,888 samples and fresh samples compared -> phase26/draws_check.md
   python experiments/phase26.py --part run --workers 4          # SEARCH: 1,944 samples, 7,776 searches; fronts saved in phase26/search_cache/
   python experiments/phase26.py --part analyse --workers 4      # baselines and errors; no search
   python experiments/phase26.py --part report                   # writes phase26/summary.md
   python experiments/phase26.py --part figures                  # writes phase26/figures/*.pdf
   python experiments/phase26.py --part expectations             # writes phase26/expectations.md
   ```

   As measured (§3.3): the run 74.4 hours of wall time, the first 22.2 with three workers and the other 52.2 with
   four, next to other jobs; the analysis 41 minutes with four workers; the report, the figures and the scoring of
   the expectations about 12 seconds together.
   The laws were drawn once, before the specification was committed, and committed with it in `phase26/laws.json`
   (commit `57a384a`, 2026-12-12 at 01:04:52; the log of the run step begins at 01:05:32); that a new draw gives the
   same file was not checked (§3.4), so restore the committed file before this step to run the evaluation on its laws
   (`git checkout -- experiments/phase26/laws.json`; `--part laws` then stops with "the laws are drawn once").
   `--part check` exits with an error if two seeds coincide or two samples share an array; its file
   `phase26/draws_check.md` is written again at each start of the job of the phase. `--part run` is resumable: it
   skips the samples already in `runs.jsonl`, reads the fronts already in `search_cache/` instead of searching again,
   and gives a sample whose run raises one more try in the same pass (the next invocation tries again); the analysis
   ignores the failed attempts. The original run ran as the job `jobs/phase26.job.json` (chain
   `jobs/phase26_chain.cmd`: the check, the run repeated until it ends without an error, at most 40 times, then the
   analysis, the report, the figures and the scoring of the expectations, and a done file), with 3 workers until
   23:20 on 12 December and 4 afterwards; `jobs/resume_all.ps1` restarted it after each interruption. `--trial` runs
   21 samples on seed index 1,990,500 and writes to `experiments/phase26/trial/` (committed; not results).
   `phase26_tables.py` (after step 21) writes the tables of the record.

21. Phase 27, the evaluation over the strength of the instruments (README §12.24). Its run step needs Julia. It
   reads `phase26/laws.json` and, for the point π = 1 of its report and figures, `phase26/analysis.jsonl`, so it
   comes after step 20.

   ```
   python experiments/phase27.py --part count                    # prints the design; writes nothing
   python experiments/phase27.py --part check                    # no search; seeds and the 1,080 samples and fresh samples compared -> phase27/draws_check.md
   python experiments/phase27.py --part run --workers 4          # SEARCH: 432 samples, 1,296 searches; fronts saved in phase27/search_cache/
   python experiments/phase27.py --part run --workers 4          # a second pass: the samples whose run raised twice in the first
   python experiments/phase27.py --part analyse --workers 4      # baselines and errors; no search
   python experiments/phase27.py --part report                   # writes phase27/summary.md
   python experiments/phase27.py --part figures                  # writes phase27/figures/*.pdf
   python experiments/phase27.py --part expectations             # writes phase27/expectations.md
   python experiments/phase26_tables.py                          # the record's tables of Phases 26 and 27 -> paper/tables/
   python experiments/phase36_arms_table.py                      # the record's Table 2 (the arms on listed laws) -> paper/tables/curves_arms.tex
   ```

   As measured (§3.3): the run 11.2 hours with four workers, its second pass within a second (every sample was
   done); the analysis 8 minutes; the report, the figures and the scoring of the expectations about 12 seconds
   together. `phase26_tables.py` was not timed.
   `phase27.py` and `phase27/draws_check.md` were committed before any search or estimate on its samples (commit
   `4940279`, 2026-12-13 at 10:01:49). Its job (`jobs/phase27.job.json`, chain `jobs/phase27_chain.cmd`) waits until
   the chain of Phase 26 has written its done file (or its failure file), so that the two do not share the cores,
   then runs the check, the run (repeated until it ends without an error, at most 40 times) and a second pass of
   it, and the other parts. `--trial` writes two samples on seed index 1,990,500 to `experiments/phase27/trial/`
   (committed; not results).

22. Phase 28, the Engel curves with two regressors on ENIGH 2022 (README §12.25). Its run step needs Julia and
   `data/enigh2022.csv` (§5.3). It runs the code of `phase26.py` at d = 2 and reads no record of another phase.

   ```
   python experiments/phase28_enigh2.py --part count             # prints the design; writes nothing
   python experiments/phase28_enigh2.py --part run --workers 1   # SEARCH: 24 units, 72 searches, the report on the 8 whole-sample units; 14.4 h
   python experiments/phase28_enigh2.py --part analyse --workers 1   # baselines, functionals, hold-out; no search; 9 min
   python experiments/phase28_enigh2.py --part report            # writes phase28/summary.md
   python experiments/phase28_tables.py                          # paper/tables/enigh2_main.tex, supp_enigh2_*.tex
   python experiments/phase28_figure.py                          # not fixed in advance: paper/figures/enigh2_food.pdf, phase28/enigh2_food.png, figure.json
   ```

   `--part count` prints the sample (32,007 households in 9,003 sampling units; the halves have 16,087 households in
   4,501 units and 15,920 in 4,502), the percentiles of the two regressors, the first-stage R² of log expenditure
   (0.482 on all households), the median point (0.9268, 4), the 28,458 households of the interior box, the mean,
   standard deviation and share of zeros of each budget share, and `run units: 24 (8 whole-sample, 16 halves); PySR
   searches: 72; identification reports: 8 (whole sample only)`, `analysis units: 16` and `derived seeds: 97,
   distinct: True`. `phase28_enigh2.py` was committed before the run on the whole sample (commit `5421435`,
   2026-12-13 at 11:35:10; the log of the run step begins at 11:36:36), and the records and the summary in `a61ab72`;
   a rerun cannot reproduce that order. The run is resumable as that of Phase 26, and the original run ran as the job
   `jobs/phase28.job.json` (chain `jobs/phase28_chain.cmd`: the count, the run repeated until it ends without an
   error, at most 20 times, the analysis and the report), next to the run of Phase 26, in one invocation. The two
   smoke tests in `phase28/smoke/` and `phase28/smoke2/` are runs of food at home on a seeded subsample of 3,000
   households (`--shares food_home --rows 3000 --out DIR`), the first with an earlier version of the script that
   measured per-capita expenditure in hundreds of pesos and the second in tens of thousands, as specified; they test
   the code and are not read by the analysis.

23. Phase 29, the candidate records of Phases 26 and 27 and the exploration of selection rules (README §12.26).
   No step needs Julia. It reads `phase26/runs.jsonl`, `analysis.jsonl` and `laws.json` and `phase27/runs.jsonl` and
   `analysis.jsonl`, and for `--part verify` their `search_cache/` folders, so it comes after steps 20 and 21.

   ```
   python experiments/phase29_candidates.py --part records --workers 3   # no search; 2,376 samples -> phase29/candidates.jsonl; 1.7 h
   python experiments/phase29_candidates.py --part verify --limit 12     # no search; 12 samples refitted from their fronts -> phase29/verify.jsonl; 5 min
   python experiments/phase29_rules.py                                   # exploratory; prints its tables, writes no file
   ```

   `--part records` is resumable (a sample with a record is skipped) and ends with a nonzero exit code if a record
   has an error (its last line counts the records with an error and those not reproduced; the committed run has 0
   and 0); the original run was the job `jobs/phase29.job.json` (chain
   `jobs/phase29_chain.cmd`: the records, repeated at most 5 times). The file it writes, `phase29/candidates.jsonl`
   (104 MB for the committed runs), is ignored by git; the repository holds `candidates.jsonl.gz`, a gzip copy
   of it, and `gzip -dk experiments/phase29/candidates.jsonl.gz` restores the plain file of the committed runs
   without this step. `phase29_rules.py` reads the plain file if it is there and the gzip copy otherwise. `--part S`
   (the S statistic of every candidate, about 50 worker-hours) was not run beyond a test of one sample
   (`phase29/reports.jsonl`) and is not a step of the chain. The script of the records was committed in `693db45`
   and the records, with `phase29_rules.py`, in `219623e`; nothing in this step was specified in advance.

24. Phase 30, the test of the distance rule on new samples (README §12.27). Its run step needs Julia. It reads
   `phase26/laws.json`, and `--part exploratory` reads `phase29/candidates.jsonl` (the plain file of step 23), so it
   comes after steps 20 and 23; it imports `phase26.py`, `phase27.py` and `phase29_candidates.py`.

   ```
   python experiments/phase30.py --part count                    # prints the design and compares its seeds with those of Phases 26 and 27; writes nothing
   python experiments/phase30.py --part exploratory              # no search; the rule on the samples it was chosen on -> phase30/exploratory.md (not evidence)
   python experiments/phase30.py --part check                    # no search; the 1,584 samples and fresh samples compared, also with Phases 26 and 27 -> phase30/draws_check.md
   python experiments/phase30.py --part run --workers 3          # SEARCH: 792 samples, 2,376 searches; run, analysis and candidate record of each; fronts saved in phase30/search_cache/
   python experiments/phase30.py --part run --workers 3          # a second pass: the samples that failed twice in the first; nothing when every sample is done
   python experiments/phase30.py --part analysis                 # writes phase30/summary.md and phase30/expectations.md
   ```

   As measured (§3.3): the check about 25 seconds, the run 21.8 hours with three workers in one pass, the analysis
   about 5 seconds; `--part count` and `--part exploratory` were not timed. `--part exploratory` writes an empty
   report if `phase29/candidates.jsonl` is missing (it does not read the gzip copy); on the records of a rerun of
   steps 20, 21 and 23 its numbers differ from the committed ones, which are those against which the thresholds of
   the expectations were set. `phase30.py`, `src/symiv/selection2.py`, `phase30/exploratory.md`, the trial and the
   job files were committed before any sample of the design was drawn (commit `299b481`, 2026-12-15 at 22:28:48; the
   job started at 22:29:01), and the records, the fronts and the summaries in `448c1dc`; a rerun cannot reproduce
   that order. `--part run` is resumable: it skips the samples that have a candidate record, reuses the run and
   analysis records and the saved fronts of a sample that was interrupted, and gives a sample that fails one more
   try in the same pass. The original run was the job `jobs/phase30.job.json` (chain `jobs/phase30_chain.cmd`: the
   check, the run repeated until it ends without an error, at most 12 times, and the analysis), and it made one
   pass. `--trial` writes 11 samples on seed index 1,990,530 to `experiments/phase30/trial/` (committed without
   their fronts; not results). No script writes the two tables of the record's Section 7.2: they were set by
   hand from `phase30/expectations.md` and `phase30/summary.md` (§6.1).

25. Phase 31, the test of the distance rule on new samples of the heteroskedastic cell (README §12.28). Its run
   step needs Julia. It reads `phase26/laws.json`, and `--part exploratory` reads `phase29/candidates.jsonl` (the
   plain file of step 23), so it comes after steps 20 and 23; it imports `phase30.py`, and through it `phase26.py`,
   `phase27.py` and `phase29_candidates.py`.

   ```
   python experiments/phase31.py --part count                    # prints the design and compares its seeds with those of Phases 26, 27 and 30; writes nothing
   python experiments/phase31.py --part exploratory              # no search; the rule on the used heteroskedastic samples of Phase 26 -> phase31/exploratory.md (not evidence)
   python experiments/phase31.py --part check                    # no search; the 432 samples and fresh samples compared, also with Phases 26, 27 and 30 -> phase31/draws_check.md
   python experiments/phase31.py --part run --workers 3          # SEARCH: 216 samples, 648 searches; run, analysis and candidate record of each; fronts saved in phase31/search_cache/
   python experiments/phase31.py --part run --workers 3          # a second pass: the samples that failed twice in the first; nothing when every sample is done
   python experiments/phase31.py --part analysis                 # writes phase31/summary.md and phase31/expectations.md
   ```

   As measured (§3.3): the check about 25 seconds, the run 8.7 hours with three workers in one pass, the analysis
   about 7 seconds; `--part count` and `--part exploratory` were not timed. `--part exploratory` reads the plain
   file `phase29/candidates.jsonl` only (not the gzip copy: unpack it first); on the records of a rerun of steps 20
   and 23 its numbers differ from the committed ones, which are those against which the thresholds of the
   expectations were set. `phase31.py`, `phase31/exploratory.md`, the trial and the job files were committed before
   any sample of the design was drawn (commit `7da503e`, 2026-12-17 at 13:59:20; the job started at 13:59:30), and
   the records, the fronts and the summaries in `1b6c955`; a rerun cannot reproduce that order. `--part run` is the
   loop of Phase 30 and is resumable in the same way. The original run was the job `jobs/phase31.job.json` (chain
   `jobs/phase31_chain.cmd`: the check, the run repeated until it ends without an error, at most 12 times, and the
   analysis), and it made one pass. `--trial` writes 6 samples on seed index 1,990,531 to
   `experiments/phase31/trial/` (committed without their fronts; not results). No script writes the table of the
   record's Section 7.3: it was set by hand from `phase31/expectations.md` (§6.1).

26. Phase 32, the distance rule on the saved candidates of Phase 28, after the fact (README §12.29). Post hoc:
   nothing in this step was specified in advance. It runs no search; it reads `phase28/runs.jsonl` and
   `phase28/analysis.jsonl` (step 22) and `data/enigh2022.csv`, and imports `phase28_enigh2.py`, `phase26.py` and
   `phase29_candidates.py`.

   ```
   python experiments/phase32_enigh2_distance.py --part records   # no search; the 24 runs of Phase 28 -> phase32/records.jsonl; 95 s
   python experiments/phase32_enigh2_distance.py --part report    # phase32/summary.md, from records.jsonl only
   ```

   As measured (§3.3): 95 seconds for the records, summed over them; the report was not timed. `--part records`
   skips the runs that have a record. On the committed records of Phase 28 the records and the summary should come
   out as committed, which was not checked by a second run; on the records of a rerun of step 22, whose searches
   give other candidates, they differ. The script, the records and the summary were committed together in
   `80fd69d`, after the results of Phase 28 had been read. The record's Section 7.5 has no table; its numbers were
   copied by hand from `phase32/summary.md` (§6.1).

27. Phase 33, the exploration of which estimate to report where the distance verdict is not positive (README
   §12.30). Exploratory: nothing in this step was specified in advance, its samples are used ones, and nothing it
   writes is evidence. It runs no search. It reads `phase26/laws.json` and the candidate records of steps 23, 24
   and 25 (`phase29/candidates.jsonl` or, if the plain file is absent, its gzip copy; `phase30/candidates.jsonl`;
   `phase31/candidates.jsonl`), and imports `phase26.py` and `phase25_common.py`.

   ```
   python experiments/phase33_explore.py --part diag --workers 2     # no search; the 3,384 used samples drawn again, diagnostics and extended control functions -> phase33/diag.jsonl; about 50 min
   python experiments/phase33_explore.py --part lm2 --workers 2      # no search; the statistic LM2 of each -> phase33/lm2.jsonl; about 12 min
   python experiments/phase33_explore.py --part nonpar --workers 2   # no search; 756 exploratory draws, first step only -> phase33/nonpar.jsonl
   python experiments/phase33_explore.py --part rules                # the 21 rules, from the candidate records and the three files above -> phase33/exploratory.md
   ```

   As measured (§3.3): about 50 minutes and about 12 minutes with two workers for the first two parts, by the
   docstring of the script; the other two were not timed and no log was kept. The first three parts skip the
   samples that have a record. `--part rules` must come last: it reads the records of the other three. On the
   committed candidate records the records and the tables should come out as committed, which was not checked by a
   second run; on the candidate records of a rerun of steps 20, 21, 24 and 25, whose searches give other
   candidates, the distances of the candidates, the constants chosen on the even half and the tables differ, while
   the diagnostics, the extended control functions and the exploratory draws, which use no candidate, do not. The
   script and its records were committed together in `e825d0b`, after the results of Phases 26 to 31 had been read.

28. Phase 34, the test of the extended control function reported behind the test LM2, on new samples (README
   §12.31). Its run step needs Julia. It reads `phase26/laws.json`; `--part exploratory` reads the candidate
   records of steps 23, 24 and 25 and `phase33/diag.jsonl` and `lm2.jsonl` of step 27, so it comes after those
   steps; it imports `phase31.py` (and through it `phase30.py`, `phase26.py`, `phase27.py` and
   `phase29_candidates.py`), `phase33_explore.py` and `src/symiv/extcf.py`.

   ```
   python experiments/phase34.py --part count                    # prints the design and compares its seeds with those of Phases 26, 27, 30, 31 and 33; writes nothing
   python experiments/phase34.py --part exploratory              # no search; 810 exploratory draws and the used candidate records -> phase34/exploratory.md, exploratory_N.jsonl (not evidence)
   python experiments/phase34.py --part check                    # no search; the 4,536 samples and fresh samples compared, also with the earlier phases -> phase34/draws_check.md
   python experiments/phase34.py --part runN --workers 3         # Part N, no search: 3,240 first-step samples -> phase34/partN.jsonl; 8 min
   python experiments/phase34.py --part run --workers 3          # Part F, SEARCH: 648 samples, 1,944 searches; run, analysis and candidate record with `ext` of each; fronts saved in phase34/search_cache/
   python experiments/phase34.py --part run --workers 3          # a second pass: the samples that failed twice in the first; nothing when every sample is done
   python experiments/phase34.py --part analysis                 # writes phase34/summary.md and phase34/expectations.md
   ```

   As measured (§3.3): the check about 57 seconds, Part N 488 seconds and the run of Part F 25.0 hours, both with
   three workers and in one pass, the analysis about 13 seconds; `--part count` and `--part exploratory` were not
   timed. On the records of a rerun of the earlier steps the numbers of `--part exploratory` on the used samples
   differ from the committed ones, which are those against which the thresholds of the expectations were set; its
   810 draws do not. `phase34.py`, `src/symiv/extcf.py`, `phase34/exploratory.md`, `exploratory_N.jsonl`, the trial
   and the job files were committed before any sample of the design was drawn (commit `f22e4c1`, 2026-12-18 at
   02:44:26; the job started at 02:44:38), and the records, the fronts and the summaries in `4cc3444`; a rerun
   cannot reproduce that order. Part N does not depend on a search, so `partN.jsonl` and the expectations N1 to N6
   are expected to come out as committed (not checked by a second run); Part F reproduces in distribution (§3.4).
   `--part runN` skips the samples that have a record, and `--part run` is the loop of Phase 30 and is resumable in
   the same way. The original run was the job `jobs/phase34.job.json` (chain `jobs/phase34_chain.cmd`: the check,
   Part N repeated until it ends without an error, at most 5 times, the run of Part F repeated in the same way, at
   most 12 times, and the analysis), and it made one pass of each. `--trial` writes 15 first-step samples and 6
   full samples on seed index 1,990,534 to `experiments/phase34/trial/` (committed without their fronts; not
   results). No script writes the table of the record's Section 7.4: it was set by hand from
   `phase34/expectations.md` (§6.1).

29. Phase 35, the extended first step of step 28 on the Engel curves with two regressors, after the fact and in an
   adapted form (README §12.32). Post hoc: nothing in this step was specified before the data of the application
   were analysed, and what it writes is a description, not a test. It runs no search and needs no Julia. It reads
   `data/enigh2022.csv`, `phase28/runs.jsonl` of step 22 and `phase32/records.jsonl` of step 26, so it comes after
   those steps; it imports `phase32_enigh2_distance.py` (and through it `phase28_enigh2.py` and
   `phase25_common.py`), `phase29_candidates.py`, `src/symiv/extcf.py` and `src/symiv/selection2.py`, and its toy
   design imports the generator of `tests/test_multi_exog.py`.

   ```
   python experiments/phase35_enigh2_extcf.py --part check              # structure only, no value of the test: can the rule of step 28 be applied as is? -> phase35/check.jsonl
   python experiments/phase35_enigh2_extcf.py --part null --workers 2   # the calibration where the condition holds: 1,200 draws on the design of the application -> phase35/null.jsonl, null.md; about 25 min
   python experiments/phase35_enigh2_extcf.py --part toy                # a toy design where the condition holds exactly: 320 samples -> phase35/toy.jsonl, and null.md again
   python experiments/phase35_enigh2_extcf.py --part records --adapted  # the application: the adapted test and estimate on the 24 runs -> phase35/records.jsonl; 52 s
   python experiments/phase35_enigh2_extcf.py --part report             # writes phase35/summary.md, from records.jsonl and, for the reading rule, null.jsonl
   ```

   As measured (§3.3): the 1,200 draws of the calibration took 3,010 seconds summed over the draws, about 25
   minutes with the two workers, and the 24 runs of the application 52.0 seconds summed over the runs (1.6 to 3.7
   seconds each); both figures are sums of the times in the records, not wall times, and `--part check`, `--part
   toy` and the two reports were not timed. No log, job file or trial was kept (§8). `check`, `null`, `toy` and
   `records` skip what has a record, so each is resumable and a rerun starts from an empty `phase35/`. `--part
   records` stops with a message unless `--adapted` is given: the rule of step 28 is not defined on this
   application (`check.jsonl`). `--part report` must come after `--part null`: the summary states which branch of
   the reading rule applies from the rate of rejections in `null.jsonl`, and says that the calibration has not been
   run when the file is absent. `--part null` writes `null.md`, with the reading rule, before its first draw and
   again at the end, `--part toy` writes it again with the toy section, and `--part nullreport` writes it from the
   two record files alone.

   Every part is a function of the data file, of the records of steps 22 and 26 and of seeds: the draws of the
   calibration use `derived_seed("phase35/null", share, sample, scheme, draw)`, the toy design the seeds 0 to 39,
   and the application the work seed of each run of step 22 (§3.4). On the committed records of steps 22 and 26
   the records and the two summaries should therefore come out as committed up to rounding, which was not checked
   by a second run. On the records of a rerun of step 22, whose searches give other formulas, the first step, the
   statistic, its p-value, x2 and the calibration are the same (they use no formula), while the report R3 and the
   distances from the formulas, which use the candidates and the selection of step 26, differ. The order in which
   the phase was done cannot be reproduced by a rerun: the script, `check.jsonl`, `null.jsonl`, `null.md`,
   `toy.jsonl` and `tests/test_extcf.py` were committed in `b7fcccd` (2026-12-19 at 13:50:09) with no statistic of
   the adapted test on a survey outcome, and `records.jsonl` and `summary.md` in `60f9909` (13:54:37). No script
   writes the paragraphs of the record's Sections 7.4 to 7.6 that use these records: their numbers were set by hand
   from `phase35/summary.md` and `phase35/null.md` (§6.1).

30. Phase 36, explorations on used samples: the strength of the instruments in conventional units, rules that try the
   listed forms before the searches, and intervals for an elasticity after the selection of a form (README §12.33).
   Exploratory: nothing in this step was specified in advance and nothing it writes is evidence. No part runs a search
   and none needs Julia. It reads the candidate records of steps 23, 24, 25 and 28, the analysis records of steps 20,
   21, 24, 25 and 28, the diagnostics of step 27 and, for `--part onereg`, the scored candidates and the analysis
   records of steps 13, 14 and 19, so it comes after all of them; `--part enigh` reads `data/enigh2022.csv`. The fourth
   part of the phase, `phase36_arms_table.py`, reads the records of step 20 only and is run with the tables of step 21.

   ```
   python experiments/phase36_strength.py --part run                           # descriptive; 4,032 samples drawn again -> phase36/strength/samples.jsonl
   python experiments/phase36_strength.py --part enigh                         # the first stage of the application of step 22 -> phase36/strength/enigh.jsonl
   python experiments/phase36_strength.py --part report                        # writes phase36/strength/cells.jsonl and strength.md
   python experiments/phase36_strength_table.py                                # Table S101 of the record supplement -> paper/tables/supp_strength.tex
   python experiments/phase36_listfirst.py --part load                         # the candidate records in one file -> phase36/listfirst/cache.pkl (derived)
   python experiments/phase36_listfirst.py --part pairs                        # exploratory; 2,688 samples -> phase36/listfirst/pairs.jsonl; 77 s
   python experiments/phase36_listfirst.py --part onereg                       # exploratory; the distance rule on the candidates of steps 13, 14 and 19 -> phase36/listfirst/onereg.jsonl; 1,402 s
   python experiments/phase36_listfirst.py --part tables                       # writes phase36/listfirst/rules.jsonl and exploratory.md; 213 s
   python experiments/phase36_inference.py --part verify --reps 200            # exploratory; the variance formula on 1,000 new samples -> phase36/inference/verify.jsonl; 127 s
   python experiments/phase36_inference.py --part run --workers 2 --blocks 5   # exploratory; 168 samples -> phase36/inference/split.jsonl; 7,450 s
   python experiments/phase36_inference.py --part pseudo                       # where the selected wrong forms converge -> phase36/inference/pseudo.jsonl; 172 s
   python experiments/phase36_inference.py --part boot                         # the bootstrap of the spline on nine samples -> phase36/inference/boot.jsonl; 296 s
   python experiments/phase36_inference.py --part flags                        # the true-form flags checked again -> phase36/inference/flags.jsonl
   python experiments/phase36_inference.py --part report                       # writes phase36/inference/results.md
   python experiments/phase36_pcf.py --part run --workers 2 --max-priority 3   # exploratory; 3,024 samples -> phase36/pcf/pcf.jsonl; 5.8 worker-hours
   python experiments/phase36_pcf.py --part report                             # writes phase36/pcf/exploratory.md
   python experiments/phase36_pcf_lf.py --part run --workers 2                 # exploratory -> phase36/pcf/lf.jsonl
   python experiments/phase36_pcf_lf.py --part report                          # writes phase36/pcf/lf.md
   python experiments/phase36_pcf_lfg.py --part run --workers 2                # exploratory; the corrected tests -> phase36/pcf/lfg.jsonl
   python experiments/phase36_pcf_lfg.py --part size                           # prints the table kept as phase36/pcf/lfg_size.txt
   python experiments/phase36_formula.py --part run --workers 2 --indices 4    # exploratory; 864 samples -> phase36/formula/formula.jsonl
   python experiments/phase36_formula.py --part report                         # writes phase36/formula/exploratory.md
   python experiments/phase36_pcf_boot.py --part run --workers 2 --indices 4   # exploratory; 456 samples -> phase36/inference/boot_pcf.jsonl; 4.2 worker-hours
   python experiments/phase36_pcf_boot.py --part report                        # writes phase36/inference/boot_pcf.md
   python experiments/phase36_enigh_formula.py --part run --workers 1          # post hoc; 24 units -> phase36/enigh/runs.jsonl
   python experiments/phase36_enigh_formula.py --part report                   # writes phase36/enigh/summary.md
   python experiments/phase36_enigh_boot.py --part run                         # post hoc; eight shares -> phase36/enigh/boot.jsonl
   python experiments/phase36_enigh_boot.py --part report                      # writes phase36/enigh/boot.md
   python experiments/phase36_enigh_size.py --part run                         # post hoc; eight shares -> phase36/enigh/size.jsonl
   python experiments/phase36_enigh_size.py --part report                      # writes phase36/enigh/size.md
   python experiments/phase36_enigh_distance.py                                # post hoc; distances and the constants of food away from home -> phase36/enigh/distance.jsonl, distance.md
   python experiments/phase36_enigh_distance.py --part boot                    # post hoc; 100 resamples of the sampling units -> phase36/enigh/constants_boot.jsonl, constants_boot.md
   python experiments/phase36_enigh_check.py                                   # post hoc; the check of the condition, 24 units -> phase36/enigh/check.jsonl, check.md; 148 s
   python experiments/phase36_enigh_weights.py --boot 99                       # post hoc; the survey weights, eight shares -> phase36/enigh/weights.jsonl, weights.md; 497 s
   python experiments/phase36_enigh_table.py                                   # writes paper/tables/app_main.tex and supp_app.tex
   ```

   `phase36_inference.py` reads the plain file `phase29/candidates.jsonl`, which step 23 writes; on the committed runs
   without step 23 unpack the copy first (`gzip -dk experiments/phase29/candidates.jsonl.gz`). The other two scripts
   read either. `--part verify` makes 300 draws per configuration unless `--reps` is given: the committed records have
   200, and the command without `--reps` would add 100 to each. `--blocks` counts the blocks of samples in the order of
   the docstring; blocks 1 to 5 are the 168 samples, and `--part count` prints what each block holds. The run was made
   by the job `jobs/phase36_inference.job.json` (chain `jobs/phase36_inference_chain.cmd`: `--part run`, repeated at
   most 3 times), in one pass; the other parts were run by hand. Both `--part run`, `pairs`, `onereg`, `verify`, `pseudo`, `boot`
   and `flags` skip what has a record. `cache.pkl` is read where it exists: delete it when the candidate records change.

   The programs from `phase36_pcf.py` on need the records in that order. Two defaults are not those of the committed
   runs: without `--max-priority 3` the first also fits the 792 samples of Phase 30, and without `--indices 4` the
   bootstrap takes all its twelve seed indices. `pcf.jsonl` (63 MB) and `boot_pcf.jsonl` (10 MB) are committed as
   `.gz` files, which every program reads where the plain file is missing. A run that adds samples writes them to the
   plain file, and from then on only that one is read, so unpack the copy before adding any. The six programs on the application read `data/enigh2022.csv`;
   all but `phase36_enigh_weights.py` read the run records of step 22, and all but it and `phase36_enigh_check.py` the
   search fronts saved by it; `phase36_enigh_distance.py` reads `phase36/enigh/runs.jsonl` and `boot.jsonl`, and
   `phase36_enigh_check.py` and `phase36_enigh_weights.py` read `runs.jsonl`, so the three come after the three others.
   They were written after the results had been read, the check and the weights after those of step 31 as well; they
   read no record of step 31, so they run here. `phase36_enigh_distance.py` (both parts), `phase36_enigh_check.py` and
   `phase36_enigh_weights.py` are not resumable: each run overwrites its files. The committed records of the weights
   were made with `--boot 99`; the default of the program is 199.

   Every part is a function of the records of the steps above and of seeds (§3.4). On the committed records the files
   should come out as committed up to rounding, the order of the rows written by two workers and the times, which was
   not checked by a second run. On the records of a rerun, whose searches give other formulas, the strength statistics
   and `verify.jsonl` are the same, since they use no formula of a search, and so are the split-sample estimates of the
   listed candidates; the rules, the one-regressor recomputation and whatever uses the search formulas differ. Section
   0 of `results.md`, section 4 of `strength.md` and the counts in the parenthesis "Expected" of `exploratory.md` are
   fixed text in the scripts, written from the committed records: they do not follow a rerun. No script writes the
   paragraphs of the record that use these records, apart from its Tables 2 and S101, or the paragraphs of the paper
   that use the records of the procedure built on the control function, apart from its Table 11 and Tables S13 to S16 of
   its supplement (`phase36_enigh_table.py`); their numbers were set by hand (§6.1).

31. Phase 37, the evaluation of the one procedure of step 30 (`symiv.formula_cf.fit_formula`, with the intervals of
   `symiv.formula_boot`) on laws and designs not used before. The specification is the docstring of
   `experiments/phase37.py`: 54 laws, six designs, three seed indices, 972 samples, and ten expectations with their
   thresholds, committed and pushed before any sample of the design was drawn (commit `d68748e`; the thresholds are
   those of commit `874937d`). It runs three searches a sample and needs Julia; it reads no record of an earlier phase.

   ```
   python experiments/phase37.py --part count               # the design and its seeds; draws nothing
   python experiments/phase37.py --part check               # draws the samples and checks them -> phase37/draws_check.md
   python experiments/phase37.py --part run --workers 3     # resumable -> phase37/runs.jsonl, analysis.jsonl, candidates.jsonl, formula.jsonl
   python experiments/phase37.py --part analysis            # writes phase37/expectations.md and summary.md
   python experiments/phase37_tables.py --laws              # -> paper/tables/supp_new_laws.tex
   python experiments/phase37_tables_971.py                 # -> paper/tables/new_*.tex, supp_new_bylaw.tex
   python experiments/phase37_figures.py                    # -> paper/figures/new_curve_n.pdf, new_curve_d.pdf
   python experiments/phase37_posthoc.py                    # post hoc -> phase37/posthoc.md, paper/tables/supp_new_posthoc.tex (no longer printed)
   python experiments/phase37_snr.py                        # post hoc -> phase37/snr.md, paper/tables/supp_snr.tex; about 10 s
   python experiments/phase37_checkn.py                     # development, post hoc; 72 new samples of n = 32,000 -> phase37/cfdev/checkn.jsonl, checkn.md; 232 s
   python experiments/phase37_cfdev_tables.py               # development; only where the records of phase37/cfdev/ exist -> paper/tables/supp_cfdev_*.tex (no longer printed); about 11 s
   ```

   The laws are data of this step, not results: `phase37/laws_d1.json`, `laws_d2.json` and `laws_d3.json` were drawn
   once by `experiments/phase37_laws.py --part draw --d 1` (and 2, 3), committed before it ran, and put together by
   `--part merge`; the program refuses to overwrite them. `phase37_tables.py --laws` writes their table alone. The
   pilot of the two designs that no earlier phase has (`experiments/phase37_designs.py --part run --workers 1`, then
   `--part report`; 144 samples on laws of Phase 26, no search) is exploratory and was read before the expectations
   were written; its records are in `phase37/pilot/`. `--trial` with `--part run` and `--part analysis` is a test of
   the code on 12 samples of a seed index that the design does not have, in `phase37/trial/`; the analysis never reads
   it. `--part run` ends with an error if a sample failed, and the same command then repeats only the samples without a
   record; `phase37_tables.py` refuses an incomplete run. The job is `jobs/phase37.job.json` (chain
   `jobs/phase37_chain.cmd`: the check, the run, the analysis), which continues from the records after an interruption.
   In the repository its description is named `jobs/phase37.job.json.ended`: one sample fails in the same way at every
   attempt, so the chain ends as failed and the logon script would start it again; rename it to run the job.

   One sample of the design fails in every pass: $d$ = 1, law a4, design `hfs`, seed index 2, one of whose 1,000
   observations has $x$ = 49,065, where exp(0.14 x) in the law overflows, so its outcome is infinite and the first step
   fails (`numpy.linalg.LinAlgError`). The failure follows from the seed and the law, so a rerun ends with the same 971
   samples and `--part run` with an error; the committed job gave up after 12 passes. `--part analysis` scores the 971
   and says so at the head of its files. The tables of the paper are written by `phase37_tables_971.py`, which calls the
   functions of `phase37_tables.py` unchanged on the 971 samples; `phase37_tables.py --laws` writes the tables of the
   laws, which need no run record; `phase37_figures.py`, `phase37_posthoc.py` and `phase37_snr.py` were written after the results
   had been read. None of the five estimates anything; section 5 of `posthoc.md` draws the samples again, and section 7 reads the
   development records of step 30 (as section 4 does) and the analysis records of steps 20 and 28.
   The numbers in the text of the paper that are not in a table were set by
   hand: those on Phase 37 (the sections `sec:full-design`, `sec:full-results`, `sec:supp-new-laws` and `sec:supp-check` of the supplement) from `summary.md`, `expectations.md`, `posthoc.md`,
   `snr.md` and `draws_check.md`; those of the development on its samples (the same sections
   of the supplement) from `phase37/cfdev/report.md` and from what `phase37_cfdev_tables.py` prints; those on how the procedure was arrived at (a section that the supplement no longer has) from the summaries of Phases 26,
   27 and 30 (README §12.23, §12.24, §12.27), of Phase 36 (`phase36/pcf/exploratory.md`, `lfg_size.txt`,
   `phase36/formula/exploratory.md`, `phase36/inference/boot_pcf.md`) and from section 7 of `posthoc.md`; those of the
   application to the Mexican survey with the first-formula rule (now only the data, the instruments and the weights, `sec:supp-app` of the supplement) from `phase36/enigh/summary.md`, `boot.md`, `size.md`, `distance.md`, `check.md` and `weights.md`;
   and those on the check of the condition at the size of the application (a paragraph that the paper no longer has)
   from `phase37/cfdev/checkn.md` (§6.1).

   `phase37_checkn.py` was written after the check had been applied to the application (step 30); it draws 72 samples
   of its own (seed index 0 under the tag `phase37/checkn`), reads `phase37/laws.json` and no run record, and skips the
   samples on record. Two of them are recorded as skipped because their outcome is not finite (law a4 with $d$ = 1 and
   law b5 with $d$ = 2, both in `hfs`), so 70 enter the report. The development on the 971 samples is not run by
   the chain. It was computed after the results had been read and chose what a later evaluation tests; it is not
   evidence for it. `phase37_cfdev.py --part run --workers 3` (then `--part report`) and `phase37_splinej.py`, both
   resumable, read the records of this step (the first also its fronts) and write `phase37/cfdev/records.jsonl`,
   `report.md` and `splinej.jsonl`, which are committed (commit `8cab6a7`; 12.4 worker-hours with three workers, and
   534 seconds; §3.3), and the paper's numbers on the development come from them. `phase37_cfdev_tables.py`, the last
   command above, writes Tables S9, S10 and S18 of the supplement from them; the chain runs it only where
   `records.jsonl` and `splinej.jsonl` exist. After a rerun of the searches the committed development records belong
   to the committed run: run `phase37_cfdev.py` and `phase37_splinej.py` again on the new records before the tables
   (with the old records removed), or move `phase37/cfdev/` aside (step 1) and keep the committed tables.
   `phase37_splineci.py --workers 3`, resumable, reads the tuning that `records.jsonl` records and writes
   `phase37/cfdev/splineci.jsonl`, which is committed (commit `4e84e44`; 971 records; 3.0 worker-hours with three
   workers; §3.3); `phase37_cfdev_tables.py` adds its rows to `supp_cfdev_intervals.tex` only where the file covers at least 99% of
   the samples, as the committed file does, so after a rerun of the searches it is run again, after `phase37_cfdev.py`
   and before the tables. `phase37_sens.py --part run --workers 3` (then `--part report`) writes `phase37/sens/`;
   `phase37_seeds.py --part sim --workers 3`, `--part app` (then `--part report`), which runs the searches again and so
   is not reproducible from its seeds, writes `phase37/seeds/`. The records of both are committed; the numbers of
   the table `tab:seeds` of the supplement and of the sentences on the two in the supplement are set by hand
   from their two `report.md` (the p-values of the application from `seeds/app.jsonl`). After the last run of
   `--part sim` two worker processes may not exit, and the pass then waits for them: this happened in our run. All
   the records are written by then; stopping those two idle processes lets the chain go on to `--part app`. The jobs are `jobs/phase37_cfdev.job.json` (`--part run` only),
   `phase37_splinej.job.json`, `phase37_splineci.job.json`, `phase37_sens.job.json` and `phase37_seeds.job.json`
   (§1).

32. Phase 38, a second evaluation: the procedure with a check of its condition, F3 (the formula of F where F reports
   one; elsewhere P if the check `symiv.cfcheck.spline_j` rejects at 5% and P's own J test does not reject at 25%; the
   spline otherwise), on laws and designs not used before. The specification is the docstring of
   `experiments/phase38.py`: 72 laws, seven cells, two seed indices, 792 samples, and fourteen expectations with their
   thresholds, committed before any sample of the design was drawn (commit `aa290ce`). It runs searches on every
   sample and needs Julia; it reads `phase38/laws.json`.

   ```
   python experiments/phase38.py --part count               # the design and its seeds; draws nothing
   python experiments/phase38.py --part check               # draws the samples and checks them -> phase38/draws_check.md
   python experiments/phase38.py --part run --workers 3     # resumable -> phase38/runs.jsonl, analysis.jsonl, candidates.jsonl, formula.jsonl, extras.jsonl, split.jsonl; 47.7 h of wall time in the committed run (§3.3); ends with exit code 1 (below)
   python experiments/phase38.py --part analysis            # writes phase38/expectations.md and summary.md
   python experiments/phase38_tables.py                     # after the analysis and before the build of the paper (§5.8): -> paper/tables/second_*.tex, supp_second_*.tex
   ```

   The laws are data of this step, not results: `phase38/laws_d1.json`, `laws_d2.json` and `laws_d3.json` were drawn
   once by `experiments/phase38_laws.py --part draw --d 1` (and 2, 3) and put together by `--part merge` (commit
   `8b5b005`); the program refuses to overwrite them, reads `phase37/laws.json`, and is not a step of the chain (about
   2.0 hours; §3.3). `--trial` with `--part run` and `--part analysis` is a test of the code on 12 samples of a seed
   index that the design does not have, in `phase38/trial/`; the analysis never reads it. `--part run` skips the
   samples whose records are all on disk, reuses the saved searches of a sample that was interrupted, and ends with
   an error if a sample failed; the same command then repeats only the samples without their records. The job was
   `jobs/phase38.job.json` (chain `jobs/phase38_chain.cmd`: the check, the run, repeated up to 12 times while samples
   are missing, and the analysis), which continues from the records after an interruption; its description is now
   `jobs/phase38.job.json.ended`, renamed when the job ended so that `resume_all.ps1` does not start it again.

   One sample fails in every pass: d = 2, law a4, cell `hfs5`, seed index 0. Its run, analysis, candidate and formula
   records are written. Its further computations (`extras.jsonl`) then stop in the step that evaluates the
   elasticities of the spline for its intervals (`phase37_cfdev.task`), with `ValueError: Found array with 0
   sample(s) (shape=(0, 1)) while a minimum of 1 is required by SplineTransformer`: in this sample the set of
   interior points over which the elasticities are averaged is empty. The error comes from the sample and the law
   and not from the searches, so a rerun meets it too. `--part run` tries the sample twice, appends two error lines
   to `extras.jsonl`, prints them and exits with code 1. Neither driver stops there: `run_all.cmd` does not test the
   exit code of a step, and `run_all.sh` writes `FAILED: phase38-run` to its log and goes on. `--part analysis` then
   scores the 791 samples that have all their records and says at the head of `expectations.md` and `summary.md`
   that the records are incomplete, and `phase38_tables.py` accepts 791 or 792 complete samples and writes their
   number in the first line of its files. Running the step again repeats only the failing sample, in about a
   minute, and is needed only if other samples are missing. In the committed run the job made 12 passes, the last
   11 over that sample alone, which left 24 error lines in `extras.jsonl`; it then ran the analysis and ended as
   failed (`phase38/logs/chain_failed.txt`; `chain_start.txt` has the time at which each pass ended).

   The first pass of the committed run took 47.7 hours of wall time with three workers on a laptop with four cores,
   about 12.3 of them with the laptop in hibernation or standby (§3.3). The records, the search fronts and the logs
   are in commit `992a363`, and the nine files directly under `phase38/` have checksums (§7). Seven of the fourteen
   expectations are met (README §12.35); §5.7 says what a rerun reproduces. `phase38_tables.py` was written after
   the results had been read; the numbers in the text of the paper are set by hand (§6.1).

33. Phase 39, an application: F3 on three public samples of household budgets, with one regressor (total expenditure)
   and one instrument in each. The specification is the docstring of `experiments/phase39.py`: 36 units (the food
   share on all the rows of each sample; the other shares of two of the samples; the food share by children group;
   and five random splits in two halves of each sample) and seven expectations, committed before any model was fitted
   on the three samples (commit `a9d7ea9`). It runs three searches a unit and needs Julia. It needs the three data
   files of §2 in `data/candidates/`, which `fetch_data.py` does not download; where one is missing the program stops
   with a message that names it, and `run_all` skips the step.

   ```
   python experiments/phase39.py --part count               # the units and their seeds; reads the three files, fits nothing
   python experiments/phase39.py --part run --workers 3     # resumable -> phase39/runs.jsonl, splits.jsonl; 66 min with 3 workers
   python experiments/phase39.py --part analysis            # from the records only -> phase39/expectations.md, summary.md
   python experiments/phase39_tables.py                     # after the analysis and before the build of the paper (§5.8): -> paper/tables/engel_*.tex, supp_engel_*.tex
   ```

   `--part trial` runs the whole program on a development sample that is not in the design (the fourth file of §2)
   and writes `phase39/trial/`; with `--trial-fast`, which `--part run` refuses, it takes every fourth row, searches of
   two iterations and 19 resamples, as a test of the code. Its results say nothing about the design. The job is
   `jobs/phase39.job.json` (chain `jobs/phase39_chain.cmd`: the count, the run, repeated up to 6 times while units are
   missing, and the analysis); the chain waited for other jobs to end so that no more than three workers ran.

   The committed run made the 36 units in one pass, with no error line, in 66 minutes with three workers (§3.3), and
   six of the seven expectations hold: A1, A2, A4, A5, A6 and A7, and not A3 (README §12.36). The records, the fronts
   of the searches (`phase39/search_cache/`, one file per unit and per half, 51) and the logs of the job
   (`phase39/logs/`) are in commit `29db2cf`. The searches run on several threads and are not reproducible from their
   seeds (§3.4), so a rerun that makes them again proposes other candidates and can select other formulas: README
   §12.34 and §12.36 show that the written form of the selected formula changes with the run of the searches and
   with the half of the sample, and its numbers much less. `--part run` reads the fronts of a unit from
   `search_cache/` where the file has them, for the same number of iterations and rows, and makes only the searches
   that are missing; every other step is seeded by the hashes of §3.4. So with the committed fronts in place and the
   two record files removed (`clear_results.py` removes `phase39/*.jsonl` and leaves `search_cache/`), the run step
   repeats everything but the searches, about 1.3 worker-hours; that rerun was not made, so the equality of its
   records with the committed ones is expected and not verified. To make the searches again, move `search_cache/`
   aside. `phase39_tables.py`, written after the results had been read, writes the tables of the paper from the 36
   records and refuses an incomplete run.

34. Phase 40, after the results of Phases 37 and 38 had been read. Two parts. The development comparison
   (`phase40_dev.py`; post hoc, not evidence) draws the samples of the two phases again, reads their saved fronts and
   refits; it chose what the paper proposes, the average of the forms that pass both tests with the interval that
   repeats the tests. The study of the tests at fixed forms (`phase40_size.py`) was specified in its docstring before
   it was run (commit `ab7031f`) and makes no search. Neither needs Julia: `--part pooled` reads the saved fronts of
   `phase37/seeds/`.

   ```
   python experiments/phase40_dev.py --design 37 --part run --workers 2      # resumable -> phase40/dev/records_37.jsonl
   python experiments/phase40_dev.py --design 38 --part run --workers 2      # -> phase40/dev/records_38.jsonl
   python experiments/phase40_dev.py --design 37 --part pooled --workers 2   # -> phase40/dev/pooled.jsonl
   python experiments/phase40_dev.py --part report                           # -> phase40/dev/report.md
   python experiments/phase40_size.py --part count                           # 238 cells, 160,400 replications, the seeds
   python experiments/phase40_size.py --part run                             # resumable, one process, 11.1 hours -> phase40/size/records.jsonl
   python experiments/phase40_size.py --part report                          # -> phase40/size/report.md
   python experiments/phase40_tables.py                                      # -> paper/tables/dev_main.tex, dev_cover.tex
   python experiments/phase40_region_tables.py                               # -> paper/tables/region_main.tex
   python experiments/phase40_region_se.py                                   # the standard errors by law of the section on where the search gains -> phase40/dev/region_se.md
   python experiments/phase40_size_tables.py                                 # -> paper/tables/size_*.tex
   python experiments/phase39_shape.py                                       # post hoc -> phase39/shape.md
   python experiments/phase37_figures_se.py                                  # post hoc -> phase37/figures_se.md
   ```

   The committed development run took 18.1 worker-hours with two workers on 1,763 samples; the refit selects the
   formula of the record in every one of them. The committed run of the tests made the 160,400 replications with none
   failed. The jobs are `jobs/phase40_dev.job.json` and `jobs/phase40_size.job.json` with their chains. Both runs are
   seeded and make no search, so a rerun is expected to reproduce the records up to floating point; that rerun was
   not made.

35. Phase 41, the study calibrated to the three household samples and the application again, specified in the
   docstring of `experiments/phase41.py` before any replication of its design was run (commit `d66de54`). It needs the
   three data files of §2 in `data/candidates/` and Julia for the searches.

   ```
   python experiments/phase41.py --part count                # 24 cells, 9,600 replications, 15 units of the application, the seeds
   python experiments/phase41.py --part app --workers 3      # -> phase41/app.jsonl
   python experiments/phase41.py --part run --workers 3      # resumable -> phase41/mc.jsonl
   python experiments/phase41.py --part report               # -> phase41/report.md
   python experiments/phase41_expect.py                      # the 18 expectations -> phase41/expectations.md
   python experiments/phase41_shape.py --workers 3           # not specified in advance -> phase41/shape.jsonl, shape.md
   python experiments/phase41_tables.py                      # -> paper/tables/calib_*.tex, engel2_*.tex
   ```

   The job is `jobs/phase41.job.json` (chain `jobs/phase41_chain.cmd`). `phase41/trial/` holds trials of the code on
   replication numbers outside the design and on the development sample; they say nothing about the design. The
   committed run took 38 minutes for the application and 25.4 hours for the 9,600 replications, with three workers;
   none failed. The Monte Carlo is seeded; its searches (600 replications) and those of the application are not
   reproducible from their seeds (§3.4), so a rerun reproduces the replications without searches up to floating
   point and the others in distribution; that rerun was not made.

   The records of the Monte Carlo are committed compressed, because the plain file (121 MB) exceeds the size limit
   of the host: `phase41/mc.jsonl.gz`. To recompute the report, the expectations and the tables from the committed
   records without the rerun, restore the plain file first (`experiments/phase41/README.md`):

   ```
   python -c "import gzip,shutil; shutil.copyfileobj(gzip.open('experiments/phase41/mc.jsonl.gz','rb'), open('experiments/phase41/mc.jsonl','wb'))"
   ```

   The plain file is ignored by git; its SHA-256 is
   `c7b7ac89283524795a88011fdea653be4eff060876cd7ad17761c0c94d4f87b5` (also in the message of commit `0a47978`).
   `phase41_shape.py` and the tables of the application need only `app.jsonl` and `app_cache/`.

36. Phase 42, the study with two regressors calibrated to the household survey of Phase 28 and the applications with
   more resamples, specified in the docstring of `experiments/phase42.py` before any replication of its design was
   run (commit `3c68a7f`). It needs `data/enigh2022.csv` (§2), the three data files of §2 in `data/candidates/`,
   `experiments/phase42/calibration.json` (committed with the specification; `clear_results.py` keeps it, and
   `--part calib` writes it again), the fronts of the application of Phase 41 (`experiments/phase41/app_cache/`,
   which `clear_results.py` does not remove) and Julia for the searches.

   ```
   python experiments/phase42.py --part count                # 19 cells, 3,660 replications, the seeds, the estimator against phase41.py
   python experiments/phase42.py --part run --workers 3      # resumable -> phase42/mc.jsonl, sens.jsonl, b399.jsonl
   python experiments/phase42.py --part app --workers 3      # 4 of the 11 units -> phase42/app.jsonl; ends with an error on the other 7
   python experiments/phase42_shares.py --check              # the points of evaluation equal those of phase42.py
   python experiments/phase42_shares.py --workers 3          # the seven other shares -> phase42/app.jsonl
   python experiments/phase42.py --part report               # -> phase42/report.md
   python experiments/phase42_expect.py                      # the 18 and 5 expectations -> phase42/expectations.md
   python experiments/phase42_tables.py                      # written after the results -> paper/tables/multi_*.tex, phase42/facts.md
   ```

   `phase42.py --part app` runs the three Engel samples and the food share of the survey, and stops on the seven
   other shares with a `KeyError`: an error of the code of the specification, which reads the calibrated truths of a
   share (the calibration file has those of food at home only) to get its points of evaluation. The specification
   is kept as committed; `phase42_shares.py` runs the same `app_task` for the seven with the points computed by the
   same lines, and was committed before any result of the phase was read. With the committed records in place every
   part finds its units done and runs nothing. The committed run was made by the jobs `jobs/phase42_chain.cmd` (the
   count, the run, the first pass of the application) and `jobs/phase42_shares_chain.cmd` (the seven shares, the
   report, the expectations); the description of the first is named `jobs/phase42.job.json.ended`, so that the logon
   script does not start it again. It took 41.5 hours of wall time for the Monte Carlo, in two sessions with a
   restart of the machine between them, 3.2 hours for the first four units of the application and 3.0 for the seven
   shares, with three workers; the wall times include pauses of the machine, and the records sum to 124.5 and 11.5
   worker-hours. None of the 4,020 units of the Monte Carlo failed. The Monte Carlo is seeded and its 320
   replications with searches run them serially with PySR's deterministic mode, so that a front is a function of its
   seed on one machine and one version of the libraries; the searches of the applications are run in the same way.
   A rerun was not made, so how far it reproduces the committed records was not measured. `phase42/trial/` holds
   trials of the code on replication numbers outside the design and on subsamples of the survey; they say nothing
   about the design.

37. Phase 44, the study of the procedure with its searches in every replication, against rivals that choose a
   polynomial's degree by AIC and by cross-validation, averages over degrees and ablations without the tests,
   specified in the docstring of `experiments/phase44.py` before any replication of its design was run (commit
   `48f9c12`). It needs what Phase 42 needs, the records of the applications of Phase 42
   (`experiments/phase42/app.jsonl`) and `experiments/phase44/calibration.json` (committed with the specification;
   `--part calib` writes it again). The records of its Monte Carlo are committed compressed
   (`experiments/phase44/mc.jsonl.gz`, 46 MB; the plain file, 175 MB, is above the size limit of the host and git
   ignores it). Restore the plain file before any part is run: without it the run takes the 4,000 units of the
   Monte Carlo as not done and computes them again, and the report and the tables find no records. The two drivers
   do it where the plain file is absent.

   ```
   python -c "import gzip,shutil; shutil.copyfileobj(gzip.open('experiments/phase44/mc.jsonl.gz','rb'), open('experiments/phase44/mc.jsonl','wb'))"
   python experiments/phase44.py --part count                # 52 cells, 17,411 units, the seeds, two checks against phase42.py
   python experiments/phase44.py --part run --workers 3      # resumable -> phase44/mc.jsonl, survey.jsonl, ctrl.jsonl, b399.jsonl, size.jsonl, app.jsonl
   python experiments/phase44.py --part report               # -> phase44/report.md
   python experiments/phase44_expect.py                      # the expectations H1 to H13 -> phase44/expectations.md
   python experiments/phase44_tables.py --partial            # -> paper/tables/p44_*.tex, paper/figures/p44_*.pdf, phase44/facts.md
   python experiments/phase44_main_tables.py                 # -> paper/tables/p44_main_*.tex, cut from those tables
   ```

   The job `jobs/phase44_chain.cmd` runs the count, the run, the report and the expectations in this order and writes
   `experiments/phase44/logs/chain_done.txt` when they have ended; `phase44_tables.py` reads the records of the design
   only if that file exists, or with `--partial`. The committed run was one pass of 71.9 hours of wall time with three
   workers, 215 worker-hours (§3.3), and none of its 17,411 units failed; its searches are run serially with PySR's
   deterministic mode, so that a front is a function of its seed on one machine and one version of the libraries. A
   rerun was not made, so how far it reproduces the committed records was not measured. The description of the job
   is named `jobs/phase44.job.json.ended`, so that the logon script does not start it again. Every part skips the units that have a record, with one
   exception: if the run is started again during or after its last block, the applications, their 11 units are
   computed again and written a second time, because `app_task` writes the number of rows of the sample into the
   field by which the run recognises a unit as done. The two records of a unit hold the same numbers, since the seeds
   are fixed; `phase44_tables.py` keeps the last, and `--part report` lists both. It did not occur in the committed
   run.

38. Phase 45, the application to the bias of the consumer price index, specified in the docstring of
   `experiments/phase45.py` before any wave of the survey other than 2022 was read (commit `e44d92c`). It needs
   `data/enigh2022.csv` (step 2) and the files that `fetch_waves.py` downloads from INEGI (§2): four more waves of
   the survey and the price indices of the cities.

   ```
   python experiments/fetch_waves.py                         # -> data/enigh{2016,2018,2020,2024}.csv, inpc_cities.csv, inpc_state_wave.csv
   python experiments/phase45.py --part count                # 9 units, the seeds, the price file, the decision rule
   python experiments/phase45.py --part run --workers 3      # resumable -> phase45/app.jsonl
   python experiments/phase45.py --part report               # -> phase45/report.md
   python experiments/phase45_expect.py                      # the decision rule and the expectations X1 to X3 -> phase45/expectations.md
   python experiments/phase45_tables.py                      # -> paper/tables/p45_*.tex, phase45/facts.md (records only)
   ```

   The job `jobs/phase45_chain.cmd` ran the last four in this order, in 3 hours 9 minutes with three workers; its
   description is named `jobs/phase45.job.json.ended`. A unit that has a record is skipped, and a unit without one
   resumes from the checkpoint of its resamples in `experiments/phase45/ckpt/`, written every ten resamples, so a
   rerun from scratch needs those files removed too (`replication/clear_results.py` lists them). The searches of
   the unit with searches see a random subsample of 32,000 rows of the pooled sample and are read from
   `experiments/phase45/search_cache/` where their fronts are saved. The price indices come from the export of
   INEGI's price-index application, an address that is not documented and may change; `fetch_waves.py` stops with
   the address it could not read. `experiments/phase45/trial/` holds the trials made on the 2022 wave before the
   specification; they say nothing about the design.

39. Compare with the committed results: `git diff --stat`, then `git diff experiments/phase4/summary.md` and the
   other summaries. §5.7 says what to expect.

### 5.5 A check: recompute from the saved searches

This does not replace §5.4; it checks that the committed summaries follow from the committed searches, in about 11
hours (about 21 with the ENIGH reanalysis of Phase 10 and the Phase 11 re-analyses, about 24 more, summed over the runs, for the Phase 12 steps, about 8 more for the Phase 13 steps and up to about 6 (the scoring was not timed apart from the searches) more for the Phase 14 steps, and up to about 3.6 more for the Phase 15 steps at the end of the list, where the scoring was not timed apart from the searches either and the other steps take under two minutes; the steps of Phases 16 to 38 at the end of the list add the times given next to each command) and without Julia. Because the scripts skip finished work, recomputing means either using a `--recompute` flag
or removing the output file first (the committed copy stays in git). The data files are needed only for the
steps on the applications: the Engel step, the ENIGH reanalysis of Phase 10, the Phase 11 and Phase 12 steps that
read them (the table of §4 names the files each script reads), the steps of Phases 15, 17, 20 and 22 on the applications, the commands of Phases 28, 32 and 35, and `phase36_strength.py --part enigh`. Phases 2 and 3 saved no fronts, so for them only the reports are regenerated from the run records.

```
python experiments/phase2_report.py
python experiments/phase3_report.py
del experiments\phase4\analysis.jsonl             # rm on POSIX
python experiments/phase4_analysis.py --workers 8                 # 3 h 22 min
python experiments/phase4_analysis.py --separation --workers 8    # about 25 min
python experiments/phase4_report.py
del experiments\phase5\inference.jsonl experiments\phase5\split.jsonl
python experiments/phase5_inference.py --workers 8                # 5 min
python experiments/phase5_split.py --workers 8                    # 4 min
python experiments/phase5_identification.py --workers 8 --recompute   # 41 min
python experiments/phase5_discrete.py
python experiments/phase5_report.py
python experiments/phase6_simulated.py --part analyze --workers 8 --recompute   # 38 min
python experiments/phase6_simulated.py --part report
python experiments/fetch_data.py --only engel
python experiments/phase6_engel.py --data data/engel95.csv --reanalyze          # 10 min
del experiments\phase7\analysis.jsonl
python experiments/phase7_budget.py --part analyze --workers 8    # 3 h 8 min
python experiments/phase7_budget.py --part report
del experiments\phase8\commonscale.jsonl experiments\phase8\hetero.jsonl
python experiments/phase8_commonscale.py --workers 8              # 1 h 46 min
python experiments/phase8_commonscale.py --report
python experiments/phase8_hetero.py --part analyze --workers 8    # 37 min
python experiments/phase8_hetero.py --part report
python experiments/phase8_sandwich.py                             # 1 min; reads no saved file, overwrites its two outputs
del experiments\phase9\analysis.jsonl
python experiments/phase9.py --part analyze --workers 8           # about 5 h
python experiments/phase9.py --part report
python experiments/fetch_data.py --only enigh
python experiments/phase10_enigh.py --reanalyze                   # about 2 h: the selection and the tests from the fronts saved in enigh.json
python experiments/fetch_data.py --only oj
python experiments/phase10_oj.py --part independence              # 2 min
python experiments/phase10_oj.py --part report
del experiments\phase11\parts\*.json
python experiments/phase11_checks.py --part figure critical holdout bic bic_verdicts bic_ar optimizer optimizer_set   # about 2 h
python experiments/phase11_checks.py --part optimizer_set --runs 64
python experiments/phase11_checks.py --part optimizer_set --runs 16   # about 35 min
python experiments/phase11_checks.py --part report
del experiments\phase11\arms.jsonl
python experiments/phase11_arms.py --part compute --workers 3     # about 5 h
python experiments/phase11_arms.py --part report
python experiments/phase11_calibrated.py --report                 # from calibrated-A.jsonl and calibrated-B.jsonl
python experiments/phase11_rerun_report.py                        # from rerun-*.jsonl
python experiments/phase11_oj.py --part report                    # from oj.jsonl and phase10/runs.jsonl
del experiments\phase12\arms.jsonl experiments\phase12\inference.jsonl
python experiments/phase12.py --part compute --workers 6          # from phase12/runs.jsonl; 13.9 h summed over the runs, about 4.5 h of wall time as run
python experiments/phase12.py --part report
python experiments/phase12_inference.py --workers 6               # minutes
python experiments/phase12_inference.py --report
python experiments/phase12_oracle.py                              # about 2 min; reads no saved file
del experiments\phase12\enigh_bases.json
python experiments/phase12_enigh.py                               # 1 h 18 min; from the candidates saved in phase10/enigh.json
python experiments/fetch_data.py --only ak
del experiments\phase12\apps_*.jsonl
python experiments/phase12_apps.py --part run --workers 5         # 1 h 41 min; from the searches saved by Phases 6, 10 and 11
python experiments/phase12_apps.py --part report
python experiments/phase12_ak.py                                  # about 9 min (the 12 of the run less its search): with ak_method_front.json in place the search is skipped
python experiments/phase11_checks.py --part figure                # after phase12_apps.py, whose ENIGH selection it draws
python experiments/phase12_tables.py                              # leaves the marked rows unchanged if the records are the committed ones
python experiments/phase13_decomp.py                              # seconds; overwrites phase13/decomp.md
del experiments\phase13\band.jsonl experiments\phase13\band_Jplus2.jsonl experiments\phase13\band_J10.jsonl experiments\phase13\untrimmed.jsonl
del experiments\phase13\selfcheck.jsonl experiments\phase13\poolreport.jsonl experiments\phase13\formulaband.jsonl
python experiments/phase13_band.py --workers 3                    # about a minute; no search
python experiments/phase13_band.py --variant Jplus2 --workers 2
python experiments/phase13_band.py --variant J10 --workers 2
python experiments/phase13_band.py --report
python experiments/phase13_untrimmed.py --workers 2               # 51 min; no search
python experiments/phase13_untrimmed.py --report
python experiments/phase13_selfcheck.py --workers 2               # minutes; no search
python experiments/phase13_selfcheck.py --report
python experiments/phase13_poolreport.py --workers 2              # about 1 h 50 min; no search
python experiments/phase13_poolreport.py --report
python experiments/phase13_plainsr.py                             # about 2 min; overwrites plainsr.jsonl and plainsr.md
python experiments/phase13_formulaband.py --workers 2             # about 1 h; no search
python experiments/phase13_formulaband.py --report
python experiments/phase13_weight.py                              # seconds; overwrites phase13/weight.md
python experiments/phase13_reruns.py --report                     # from reruns.jsonl and reruns_arms.jsonl
del experiments\phase13\fullset.jsonl experiments\phase13\conditions.jsonl experiments\phase13\unguarded.jsonl experiments\phase13\union.jsonl
python experiments/phase13_fullset.py --workers 2                 # 1 h 38 min; no search
python experiments/phase13_fullset.py --report
python experiments/phase13_conditions.py --part conditions --workers 2   # 2.3 min; no search
python experiments/phase13_conditions.py --part unguarded --workers 2    # 1 h 1 min; no search
python experiments/phase13_conditions.py --report
python experiments/phase13_guards.py                              # about 10 min; no search; overwrites phase13/guards.md
python experiments/phase13_union.py --workers 2                   # about 1 h 10 min; no search; from the fronts of phase12/runs.jsonl and phase13/reruns.jsonl
python experiments/phase13_union.py --report
del experiments\phase14\arms.jsonl experiments\phase14\analysis.jsonl
python experiments/phase14.py --part run --workers 3              # with runs.jsonl in place no search is made: the 708 saved fronts are scored again; at most the 5.0 h of the run with searches (not timed apart)
python experiments/phase14.py --part analyse --workers 3          # 1 h 12 min; no search
python experiments/phase14.py --part report
python experiments/phase14_tables.py                              # leaves the two tables of the laws unchanged
del experiments\phase15\arms.jsonl experiments\phase15\analysis.jsonl
python experiments/phase15.py --part run --workers 3              # with runs.jsonl in place no search is made: the 512 saved fronts are scored again; at most the 3 h 34 min of the run with searches (not timed apart)
python experiments/phase15.py --part analyse --workers 3          # 14 s; no search
python experiments/phase15.py --part report
python experiments/phase15_tables.py                              # leaves the two tables of the record unchanged
python experiments/phase15_exploration.py --workers 3             # 57 s; no search; overwrites exploration.jsonl and exploration.md; from phase12/arms.jsonl and phase14/arms.jsonl
python experiments/phase15_enigh.py                               # 28 s; no search; overwrites enigh_check.json and enigh_check.md; needs data/enigh2022.csv and phase12/apps_enigh.jsonl
del experiments\phase16\arms.jsonl experiments\phase16\analysis.jsonl
python experiments/phase16.py --part run --workers 3              # with runs.jsonl in place no search is made: the 384 saved fronts are scored again; at most the 4 h 18 min of the run with searches (not timed apart)
python experiments/phase16.py --part analyse --workers 3          # 47 s; no search
python experiments/phase16.py --part report
python experiments/phase16_tables.py                              # leaves the table of the record unchanged
del experiments\phase17\arms.jsonl experiments\phase17\analysis.jsonl experiments\phase17\sensitivity.jsonl experiments\phase17\size.jsonl
python experiments/phase17.py --part run --workers 3              # with runs.jsonl in place no search is made: the 1,420 saved runs are scored again; at most the 15.0 h of the run with searches (not timed apart)
python experiments/phase17.py --part analyse --workers 3          # 8 h 23 min; no search
python experiments/phase17.py --part report
python experiments/phase17_size.py --part run --workers 1         # 8 h 23 min with 1 worker; no search; reads no record
python experiments/phase17_size.py --part report
python experiments/phase17_sensitivity.py --part run --workers 3  # 1 h 30 min; no search; from the fronts of phase17/runs.jsonl
python experiments/phase17_sensitivity.py --part report
python experiments/phase17_enigh.py --part analyse --redo         # 33 min; no search: the fronts saved in enigh_use.json are kept; needs data/enigh2022.csv, phase10/enigh.json and phase12/apps_enigh.jsonl
python experiments/phase17_enigh.py --part report
python experiments/phase17_tables.py                              # leaves the eight tables of the record unchanged
python experiments/phase21_reanalysis.py --part check             # on the committed records of Phases 12 and 14 to 17: the headline counts of the record, asserted
del experiments\phase18\arms.jsonl experiments\phase18\analysis.jsonl experiments\phase18\stable_check.jsonl
python experiments/phase18.py --part run --workers 3              # with runs.jsonl in place no search is made: the 512 samples are scored again; 33.6 h summed over the samples (not timed apart as wall time)
python experiments/phase18.py --part analyse --workers 3          # 68 min; no search
python experiments/phase18.py --part report
python experiments/phase18_expectations.py --part stable          # 74 s; no search
python experiments/phase18_expectations.py --part report
python experiments/phase18_byseed.py
del experiments\phase19\stat_sets.jsonl experiments\phase19\stat_size.jsonl experiments\phase19\fullset.jsonl experiments\phase19\audit.jsonl
python experiments/phase19_stat.py --part sets --workers 3        # 1 h 1 min; no search
python experiments/phase19_stat.py --part size --workers 3        # 5 h 17 min; no search; reads no record
python experiments/phase19_stat.py --part report
python experiments/phase19_fullset.py --part run --workers 3      # 3 h 34 min; no search
python experiments/phase19_fullset.py --part report
python experiments/phase19_audit.py --part run --workers 3        # 7 h 58 min; no search
python experiments/phase19_audit.py --part report
del experiments\phase20\weighted.jsonl experiments\phase20\stability.jsonl experiments\phase20\exclusion.jsonl experiments\phase20\exclusion_quad.jsonl
del experiments\phase20\uncertainty.jsonl experiments\phase20\rank.jsonl experiments\phase20\oj.jsonl experiments\phase20\oj_audit.jsonl
python experiments/phase20_weighted.py --part run --only analyse boot:UW      # from weighted_front.json; about 40 min summed
python experiments/phase20_stability.py --part run                            # from stability_fronts.json; 57 min summed
python experiments/phase20_exclusion.py --part run                            # 117 min
python experiments/phase20_exclusion.py --part quad --only lin:-1 lin:-2 sq:+1 sq:+2
python experiments/phase20_uncertainty.py --part run                          # 5.9 h summed
python experiments/phase20_rank.py --part run                                 # 24.5 min
python experiments/phase20_oj.py --part run                                   # 87 min
python experiments/phase20_oj.py --part audit                                 # 216 s
python experiments/phase20_domain.py --part run                               # seconds; rewrites domain.jsonl
python experiments/phase20_weighted.py --part report                          # and --part report of stability, exclusion, uncertainty, rank, domain, oj
python experiments/phase20_figure.py --part figure
python experiments/phase20_figure.py --part report
del experiments\phase21\metrics.jsonl experiments\phase21\tplreport.jsonl
python experiments/phase21_reanalysis.py --part metrics --workers 3           # 335 s; no search
python experiments/phase21_reanalysis.py --part tplreport --workers 3         # 5 h 37 min; no search
python experiments/phase21_reanalysis.py --part report
del experiments\phase22_checks\stable.jsonl experiments\phase22_checks\defect_a_rows_v2.jsonl
python experiments/phase22_checks/defect_a_cf_deviation.py --part run --budget 100000   # 15 min
python experiments/phase22_stable.py --part run --budget 100000               # 22 min summed
python experiments/phase22_stable.py --part report
del experiments\phase24\arms.jsonl experiments\phase24\analysis.jsonl
python experiments/phase24.py --part check                    # no search; rewrites draws_check.md
python experiments/phase24.py --part run --workers 2          # with runs.jsonl in place no search is made: the 1,152 samples are scored again; 28.9 h summed over the samples (not timed apart as wall time)
python experiments/phase24.py --part analyse --workers 2      # 34 min; no search
python experiments/phase24.py --part report
python experiments/phase24.py --part expectations
del experiments\phase26\runs.jsonl experiments\phase26\analysis.jsonl
python experiments/phase26.py --part check                    # no search; rewrites draws_check.md
python experiments/phase26.py --part run --workers 4          # with search_cache/ in place no search is made: the 1,944 samples are scored again
python experiments/phase26.py --part analyse --workers 4      # no search
python experiments/phase26.py --part report
python experiments/phase26.py --part figures
python experiments/phase26.py --part expectations
del experiments\phase27\runs.jsonl experiments\phase27\analysis.jsonl
python experiments/phase27.py --part check                    # no search; rewrites draws_check.md
python experiments/phase27.py --part run --workers 4          # with search_cache/ in place no search is made: the 432 samples are scored again
python experiments/phase27.py --part analyse --workers 4      # no search
python experiments/phase27.py --part report
python experiments/phase27.py --part figures
python experiments/phase27.py --part expectations
python experiments/phase26_tables.py
python experiments/phase36_arms_table.py
del experiments\phase28\runs.jsonl experiments\phase28\analysis.jsonl
python experiments/phase28_enigh2.py --part run --workers 1   # with search_cache/ in place no search is made; about 12.3 h (the run less its searches; not measured)
python experiments/phase28_enigh2.py --part analyse --workers 1   # 9 min; no search
python experiments/phase28_enigh2.py --part report
python experiments/phase28_tables.py
python experiments/phase28_figure.py
del experiments\phase29\candidates.jsonl experiments\phase29\verify.jsonl
python experiments/phase29_candidates.py --part records --workers 3   # no search; 1.7 h
python experiments/phase29_candidates.py --part verify --limit 12     # no search; 5 min
python experiments/phase29_rules.py                                   # prints its tables
del experiments\phase30\runs.jsonl experiments\phase30\analysis.jsonl experiments\phase30\candidates.jsonl
python experiments/phase30.py --part exploratory              # no search; needs phase29/candidates.jsonl
python experiments/phase30.py --part check                    # no search; rewrites draws_check.md
python experiments/phase30.py --part run --workers 3          # with search_cache/ in place no search is made: the 792 samples are scored again
python experiments/phase30.py --part analysis
del experiments\phase31\runs.jsonl experiments\phase31\analysis.jsonl experiments\phase31\candidates.jsonl
python experiments/phase31.py --part exploratory              # no search; needs phase29/candidates.jsonl
python experiments/phase31.py --part check                    # no search; rewrites draws_check.md
python experiments/phase31.py --part run --workers 3          # with search_cache/ in place no search is made: the 216 samples are scored again
python experiments/phase31.py --part analysis
del experiments\phase32\records.jsonl
python experiments/phase32_enigh2_distance.py --part records   # post hoc; no search; 95 s
python experiments/phase32_enigh2_distance.py --part report
del experiments\phase33\diag.jsonl experiments\phase33\lm2.jsonl experiments\phase33\nonpar.jsonl
python experiments/phase33_explore.py --part diag --workers 2     # exploratory; no search; about 50 min
python experiments/phase33_explore.py --part lm2 --workers 2      # no search; about 12 min
python experiments/phase33_explore.py --part nonpar --workers 2   # no search; 756 exploratory draws
python experiments/phase33_explore.py --part rules                # rewrites phase33/exploratory.md
del experiments\phase34\partN.jsonl experiments\phase34\exploratory_N.jsonl
del experiments\phase34\runs.jsonl experiments\phase34\analysis.jsonl experiments\phase34\candidates.jsonl
python experiments/phase34.py --part exploratory              # no search; needs the candidate records of Phases 29 to 31 and phase33/diag.jsonl, lm2.jsonl
python experiments/phase34.py --part check                    # no search; rewrites draws_check.md
python experiments/phase34.py --part runN --workers 3         # no search; the 3,240 first-step samples; 8 min
python experiments/phase34.py --part run --workers 3          # with search_cache/ in place no search is made: the 648 samples are scored again
python experiments/phase34.py --part analysis
del experiments\phase35\check.jsonl experiments\phase35\null.jsonl experiments\phase35\toy.jsonl experiments\phase35\records.jsonl
python experiments/phase35_enigh2_extcf.py --part check              # post hoc; no search; structure only
python experiments/phase35_enigh2_extcf.py --part null --workers 2   # no search; the 1,200 draws of the calibration; about 25 min
python experiments/phase35_enigh2_extcf.py --part toy                # no search; the 320 samples of the toy design
python experiments/phase35_enigh2_extcf.py --part records --adapted  # no search; the 24 runs of the application; 52 s
python experiments/phase35_enigh2_extcf.py --part report
del experiments\phase36\strength\samples.jsonl experiments\phase36\strength\enigh.jsonl
del experiments\phase36\listfirst\cache.pkl experiments\phase36\listfirst\pairs.jsonl experiments\phase36\listfirst\onereg.jsonl
del experiments\phase36\inference\verify.jsonl experiments\phase36\inference\split.jsonl experiments\phase36\inference\pseudo.jsonl experiments\phase36\inference\boot.jsonl experiments\phase36\inference\flags.jsonl
gzip -dk experiments/phase29/candidates.jsonl.gz             # if the plain file is not there; phase36_inference.py needs it
python experiments/phase36_strength.py --part run            # descriptive; no search
python experiments/phase36_strength.py --part enigh
python experiments/phase36_strength.py --part report
python experiments/phase36_strength_table.py
python experiments/phase36_listfirst.py --part load          # exploratory; no search
python experiments/phase36_listfirst.py --part pairs         # 77 s
python experiments/phase36_listfirst.py --part onereg        # 1,402 s
python experiments/phase36_listfirst.py --part tables        # 213 s
python experiments/phase36_inference.py --part verify --reps 200            # exploratory; no search; 127 s
python experiments/phase36_inference.py --part run --workers 2 --blocks 5   # 7,450 s
python experiments/phase36_inference.py --part pseudo                       # 172 s
python experiments/phase36_inference.py --part boot                         # 296 s
python experiments/phase36_inference.py --part flags
python experiments/phase36_inference.py --part report
python experiments/phase36_pcf.py --part run --workers 2 --max-priority 3   # 5.8 worker-hours; no search
python experiments/phase36_pcf.py --part report
python experiments/phase36_pcf_lf.py --part run --workers 2
python experiments/phase36_pcf_lf.py --part report
python experiments/phase36_pcf_lfg.py --part run --workers 2
python experiments/phase36_pcf_lfg.py --part size
python experiments/phase36_formula.py --part run --workers 2 --indices 4
python experiments/phase36_formula.py --part report
python experiments/phase36_pcf_boot.py --part run --workers 2 --indices 4   # 4.2 worker-hours
python experiments/phase36_pcf_boot.py --part report
python experiments/phase36_enigh_formula.py --part run --workers 1          # post hoc
python experiments/phase36_enigh_formula.py --part report
python experiments/phase36_enigh_boot.py --part run
python experiments/phase36_enigh_boot.py --part report
python experiments/phase36_enigh_size.py --part run
python experiments/phase36_enigh_size.py --part report
python experiments/phase36_enigh_distance.py                 # post hoc; overwrites distance.jsonl and distance.md
python experiments/phase36_enigh_distance.py --part boot     # overwrites constants_boot.jsonl and constants_boot.md
python experiments/phase36_enigh_check.py                    # post hoc; overwrites check.jsonl and check.md; 148 s
python experiments/phase36_enigh_weights.py --boot 99        # post hoc; overwrites weights.jsonl and weights.md; 497 s
python experiments/phase36_enigh_table.py
del experiments\phase37\runs.jsonl experiments\phase37\analysis.jsonl experiments\phase37\candidates.jsonl experiments\phase37\formula.jsonl
python experiments/phase37.py --part check                    # no search; rewrites draws_check.md; about 25 s
python experiments/phase37.py --part run --workers 3          # with search_cache/ in place no search is made: the 972 samples are scored again (971 with records); 33.5 worker-hours
python experiments/phase37.py --part analysis                 # about 40 s
python experiments/phase37_tables.py --laws
python experiments/phase37_tables_971.py
python experiments/phase37_figures.py
python experiments/phase37_posthoc.py
python experiments/phase37_snr.py                             # post hoc; rewrites snr.md and supp_snr.tex; about 10 s
del experiments\phase37\cfdev\checkn.jsonl
python experiments/phase37_checkn.py                          # development, post hoc; no search; 232 s
python experiments/phase37_cfdev_tables.py                    # development; from the committed records of phase37/cfdev/; about 11 s
del experiments\phase38\runs.jsonl experiments\phase38\analysis.jsonl experiments\phase38\candidates.jsonl experiments\phase38\formula.jsonl experiments\phase38\extras.jsonl experiments\phase38\split.jsonl
python experiments/phase38.py --part check                    # no search; rewrites draws_check.md; about 20 s
python experiments/phase38.py --part run --workers 3          # with search_cache/ in place no search is made: the 792 samples are scored again (791 with all their records); about 35 worker-hours; exit code 1
python experiments/phase38.py --part analysis                 # not timed
python experiments/phase38_tables.py                          # not timed
```

The saved fronts of Phase 30 are in `phase30/search_cache/` (commit `448c1dc`); with them its run step repeats the
scoring, the analysis and the candidate records, 26.5 worker-hours summed over the samples (§3.3; not timed apart
as wall time). Those of Phase 31 are in `phase31/search_cache/` (commit `1b6c955`), and its run step then repeats
9.1 worker-hours of scoring, analysis and candidate records (§3.3; not timed apart). Those of Phase 34 are in
`phase34/search_cache/` (commit `4cc3444`), and its run step then repeats 25.7 worker-hours of scoring, analysis,
candidate records and their extension (§3.3; not timed apart); its Part N has no search to save. Those of Phase 37
are in `phase37/search_cache/` (commit `f5fb7b6`), one file per sample with the fronts of its three searches; with
them and `phase37/laws.json` in place and its four record files removed, its run step makes no search and
repeats P's scoring and analysis, the candidate records and F with its bootstrap, L, the true form and the adaptive
sieve, 33.5 worker-hours summed over the samples (§3.3; not timed apart as wall time). The sample that fails in
§5.4 fails here too, before any search. Its check at n = 32,000 runs no search, so it is repeated in full once its
records are removed. The results by signal-to-noise and the tables of the development estimate nothing and are
repeated in full from the committed records (about 10 and 11 seconds). The development itself runs no search: with
the fronts in place and `phase37/cfdev/records.jsonl` and `splinej.jsonl` removed, `phase37_cfdev.py --part run
--workers 3`, `--part report` and `phase37_splinej.py` repeat it (12.4 worker-hours with three workers, and 534
seconds; §3.3), which was not checked by a second run. The fronts of Phase 38 are in `phase38/search_cache/` (commit
`992a363`), one file per sample with the fronts of its three searches and one more for each of the 288 samples of
the split; with them and `phase38/laws.json` in place and its six record files removed, its run step makes no
search and repeats everything else, about 35 worker-hours summed over the samples (the 126.5 of its records less
the 91.5 of its searches, §3.3; not timed apart as wall time). The sample that fails in §5.4 fails here too, and
the step exits with code 1. That was not checked by a second run. Phases 32, 33, 35
and 36 run no search, so their commands are those of §5.4. Phase 29 runs no search, so its two commands are those of §5.4; with the committed records of Phases
26 and 27 in place they should write the committed `candidates.jsonl.gz` (after `gzip`) and `verify.jsonl` again,
which was not checked by a second run.

The saved fronts of Phases 26 and 27 are in `phase26/search_cache/` (commit `f2f109d`) and `phase27/search_cache/`
(commit `114835f`); without them the two run commands above search again. With them, what the run steps repeat is
the scoring, 95.4 and 14.1 worker-hours summed over the samples of the two phases (§3.3), and the analyses took 41
and 8 minutes with four workers. The run steps were not timed without their searches.

The Angrist–Krueger step, the synthetic Engel test, the orange-juice runs and the ENIGH hold-out check are not in
this list: they save no fronts and rerun their searches, so they belong to §5.4. So do the replications of the
calibrated simulation and the rerun of Phases 2 and 3, of which only the reports are regenerated here; the rerun
saved its fronts, and its report repeats neither selection, which is stored in the records. Of Phase 12, the 748
searches belong to §5.4; everything else is in the list, the Angrist–Krueger run included, because it saved its
front. `phase12/laws.json` and `phase12/runs.jsonl` must stay in place: the first is an input of every Phase 12
step and the second holds the searches. Of Phase 13, every step but the repetition of the searches involves no search and is in the list (the count, the bands, the reports
with the untrimmed distance, the fits of the selected form, the reports of the pool, the score of the search's own
pick, the band from the formula confidence set, the recount at other weights, the verdict over the whole accepted
set, the conditions of the theory with the unguarded report, the guards one at a time and the four searches
pooled); the 456 repeated searches belong
to §5.4, and here only their report is regenerated from the saved records. `phase13_plainsr.py` reads the pick of
each search from `phase12/runs.jsonl`, which must stay in place, and `phase13_union.py` reads the fronts of
`phase12/runs.jsonl` and of `phase13/reruns.jsonl`, which must stay in place too. That the Phase 13 steps rewrite their committed files exactly is
expected from their construction (seeded draws, no search) and was not checked by a second run. Of Phase 14, the
708 searches belong to §5.4. With `phase14/laws.json` and `phase14/runs.jsonl` in place and `arms.jsonl` removed,
`--part run` makes no search and scores the saved fronts again; the analysis and the report follow from those
rows. That they rewrite the committed files exactly is expected for the same reason and was not checked either.
Of Phase 15, the 512 searches belong to §5.4. With `phase15/laws.json` and `phase15/runs.jsonl` in place and
`arms.jsonl` removed, `--part run` makes no search and scores the saved fronts again (if the process does not exit
after `[512/512]`, see step 11 of §5.4); the analysis, the report and the two tables of the record follow from those
rows. That these steps rewrite the committed files exactly is expected and was not checked by a second run.
`phase15_exploration.py` reads `phase12/arms.jsonl` and `phase14/arms.jsonl`, and `phase15_enigh.py` reads
`phase12/apps_enigh.jsonl`, so they come after the Phase 12 and Phase 14 steps of this list, or use the committed
files; the exploration was run twice and gave byte-identical `exploration.jsonl` and `exploration.md` (its rows are
written in the order of the input, whatever the number of workers). Of Phase 16, the 384 searches belong to §5.4.
With `phase15/laws.json` and `phase16/runs.jsonl` in place and `phase16/arms.jsonl` removed, `--part run` makes no
search and scores the 384 saved fronts again; that scoring was not timed apart from the searches, so its cost is at
most the 4 h 18 min of the original run. The analysis (47 s), the report and the table of the record follow from
those rows. That these steps rewrite the committed files exactly is expected and was not checked by a second run.
Of Phase 17, the 1,420 plain and 320 distilled searches belong to §5.4. With `phase17/laws.json` and
`phase17/runs.jsonl` in place and `phase17/arms.jsonl` removed, `--part run` makes no search and scores the saved
fronts again, the six candidate sets where a distilled front was saved; that scoring was not timed apart from the
searches, so its cost is at most the 15.0 h of the original run (its `secs` fields sum to 23.9 h over the runs,
with 3 workers). The analysis (8 h 23 min), the report and the tables of the record follow from those rows. The size
study involves no search and no record and is recomputed whole; the sensitivity study is recomputed from the saved
fronts. Of the ENIGH study the three searches belong to §5.4; their fronts are saved in `enigh_use.json`, which
must stay in place, and `--part analyse --redo` computes the selections, the sets, the functionals and the
bootstrap again from them (`--redo` on `--part analyse` does not search; this was read in the script and not
tried). `laws.json` must stay in place: `--part laws` refuses to draw over it. That these steps rewrite the
committed files exactly is expected from their construction (seeded draws, no search) and was not checked by a
second run.
Of Phase 18, the 2,560 searches belong to §5.4. With `phase18/laws.json` and `phase18/runs.jsonl` in place and
`phase18/arms.jsonl` removed, `--part run` makes no search and scores the 5,056 candidate sets again from the saved
fronts; the `secs` fields of that scoring sum to 33.6 hours over the 512 samples, and its wall time without the
searches was not measured. The analysis, the report, the stable check, the scoring of the expectations and the
table by seed follow from those rows. Phases 19, 21 and 22 run no search and are recomputed whole from the records
of Phases 12 to 17 (and, for Phase 22, of Phases 20 and 21), which must be in place. `phase21_reanalysis.py --part
check` is the one step that belongs to this check and not to the full rerun: it asserts that the committed records
give the headline counts quoted in the record. `phase21_chronology.py` is not in the list: on the original machine
it read logs that are not in the repository (§5.4, step 17), and without them it writes another file. Of Phase 20,
the six searches belong to §5.4; their fronts are in `weighted_front.json` and `stability_fronts.json`, which must
stay in place, and the commands recompute everything else. The trial units of `weighted.jsonl` and
`uncertainty.jsonl` (seven rows, §5.4, step 16) are not recomputed, so those two files come out with 6 and 64 rows
against the committed 8 and 69; the summaries do not use the missing rows. `defect_b_ar_pinv.py` is not in the
list: its rows depend on where its time budget stops it. Of Phase 24, the 3,456 searches belong to §5.4. With
`phase18/laws.json` and `phase24/runs.jsonl` in place and `phase24/arms.jsonl` and `analysis.jsonl` removed, `--part
run` makes no search and scores the 5,040 candidate sets again from the saved fronts; the `secs` fields of that
scoring sum to 28.9 hours over the 1,152 samples, and its wall time without the searches was not measured. The check
of the draws involves no search and no record and is recomputed whole; the analysis, the report and the scoring of
the expectations follow from the scored rows. Of Phases 26 to 28, 30 and 31, the searches (7,776, 1,296, 72, 2,376 and 648) belong to
§5.4. Their fronts are not in the run records but in the `search_cache/` folder of each phase, one file per sample or
unit, which must stay in place: with it, `--part run` reads every front from there and makes no search, so these
commands need no Julia; without it, they search again. `phase26/laws.json` must stay in place too. The checks of
the draws involve no search and are recomputed whole; the analyses, the reports, the figures, the scoring of the
expectations and the tables follow from the scored rows. That the steps of Phases 18 to 22, 24 and 26 to 38 rewrite
the committed files exactly is expected from their construction and was not checked by a second run.

Expected outcome: the rows and the summaries are those committed, with these exceptions: the `seconds` fields of
`engel.json` and the "N s" at the end of the detail lines in `engel.md`; and the **row order** of the JSONL files
written by several workers (`identification.jsonl`, `inference.jsonl`, `split.jsonl`, `commonscale.jsonl`,
`hetero.jsonl`, the `analysis.jsonl` files, `arms.jsonl`, `inference.jsonl` and the `apps_*.jsonl` files of Phase 12, and the `band*.jsonl`, `untrimmed.jsonl`, `selfcheck.jsonl`, `poolreport.jsonl`, `formulaband.jsonl`, `reruns.jsonl`, `reruns_arms.jsonl`, `fullset.jsonl`, `conditions.jsonl`, `unguarded.jsonl` and `union.jsonl` files of Phase 13, and `arms.jsonl` and `analysis.jsonl` of Phase 14, of Phase 15, of Phase 16 and of Phase 17, with `size.jsonl` and `sensitivity.jsonl` of Phase 17, `arms.jsonl` and `analysis.jsonl` of Phase 18, the four `*.jsonl` files of Phase 19, those of Phase 20 written with more than one worker, `metrics.jsonl` and `tplreport.jsonl` of Phase 21, `arms.jsonl` and `analysis.jsonl` of Phase 24, and `runs.jsonl` and `analysis.jsonl` of Phases 26 and 27), which differs from run to run while the rows are the same; and the `secs`, `seconds` and `task_seconds` fields of the records of Phases 12 to 22 and 24 (in Phase 24 also `secs_search`, `secs_scoring` and `times`) and the time fields and process numbers of the records of Phases 26 to 28 (`secs`, `run_secs`, `refit_secs`, `report_secs`, `check_secs`, `worker_secs`, `baseline_secs`, `analysis_secs` and the like, and `pid`), with the lines of the summaries of Phases 18 to 22, 24 and 26 to 28 that print times (in `enigh_use.json` and in the section "Timings" of `enigh_use.md` as well), which are wall times, with the line "Median seconds per run" at the end of `phase13/formulaband.md` and of `phase13/fullset.md` and the line "Scoring time of the pooled set" at the end of `phase13/union.md`. §3.4
says which part of this expectation was verified. To compare ignoring order:

```
python -c "import json,subprocess as s;f='experiments/phase5/identification.jsonl';a=sorted(s.run(['git','show','HEAD:'+f],capture_output=True,text=True,encoding='utf-8').stdout.splitlines());b=sorted(open(f,encoding='utf-8').read().splitlines());print('identical rows' if a==b else 'DIFFERENT')"
```

(replace the path for the other files). The reports read the rows in any order and are unchanged.

### 5.6 Partial reruns

- The Phase 2 Monte Carlo with 5 seeds per cell (20 runs, about 15 minutes): `python experiments/phase2.py --part
  main --seeds 5` after moving `experiments/phase2/runs.jsonl` aside, then `phase2_report.py`.
- The identification diagnostic alone: `phase5_identification.py --recompute` (41 min; only the Phase 4 fronts and
  analysis are needed).
- The comparison of statistics on a few runs: `phase8_commonscale.py --workers 8 --limit 20` after moving
  `experiments/phase8/commonscale.jsonl` aside, then `--report`.
- A Phase 2 or Phase 3 run under the current rule instead of the one those phases were run with: change `OLD_RULE`
  at the top of `experiments/phase2.py` or `phase3.py` to `dict()`. The committed tables of README §12.1 and §12.2
  are not of that rule; `phase11_rerun.py` runs the same units with the fronts saved and selects under both rules
  (README §12.10, `phase11/rerun.md`).
- A search grid into a separate directory, leaving the committed records untouched: `phase4.py --grid nomax --out-dir
  some/dir`.
- The budget experiment on a tiny budget, to test the pipeline: `phase7_budget.py --part search --smoke --out-dir
  some/dir`, then `--part analyze` and `--part report` with the same `--out-dir`.

### 5.7 What to expect from the full rerun

**Must match exactly** (they depend on the data, not on the search): the oracle and wrong-form IV rows of Phase 3;
the first-stage F statistics of every cell and of the applications (Engel: F = 31 to 59; Angrist–Krueger: 4.9 with
30 instruments and 34 with 3); the Angrist–Krueger OLS and 2SLS returns (0.071 and 0.089 with 30 instruments; 0.103
with 3); the sieve-2SLS J statistics; the S tests of the fixed Working–Leser and quadratic Engel forms and the AR
interval of the quadratic term; the separation margins of `separation.json` for formulas that appear again; the
discrete-instrument table.

**Match in distribution**: every recovery, coverage and beater rate, the selected formulas and their errors, the
identification verdict shares. Each summary prints a 95% Wilson interval next to each rate; a replication should fall
inside them in about 19 cases out of 20. The headline cells (README §12.3, 50 seeds) have intervals of ±7 to ±14
points; 12-seed cells are wider. The qualitative findings of README §12 (the log and power laws are recovered in
most runs under D1 and D3, and under the weak instrument of D5 in a minority of runs for the power law and with
constants the data do not determine; the structure term's gain; recovery rising with n up to 5,000; the Engel and
labour-supply shapes; what the budget experiment shows; the ranking of the selection statistics with and without
heteroskedastic errors) do not hinge on any single cell.

**The confirmatory evaluation (README §12.11).** Its data, laws and candidate sets are fixed by seeds and by
`phase12/laws.json`, which `--part laws` reproduces exactly with the pinned NumPy; its searches are not seeded. A
rerun therefore gives other counts in every table of `phase12/summary.md`. The decision between the candidate sets
rested on 253 against 242 recoveries in 688 runs (59 and 48 discordant pairs, p = 0.33): a rerun is expected to
leave the method unchanged, since the rule keeps the plain front with the templates unless the pool recovers
significantly more often, and to reproduce the two opposite differences on and off the menu, which are large (47
against 1 and 12 against 47 discordant pairs). The record's method is the one decided on the committed runs,
whatever a rerun gives. The steps on the applications other than Angrist–Krueger involve no search and must give
the committed files from the committed searches.

**The further analyses of the confirmatory runs (README §12.12).** With the committed records of Phase 12 in place,
`phase13/decomp.md`, the three band files, `untrimmed.jsonl`, `selfcheck.jsonl`, `poolreport.jsonl`, `plainsr.jsonl`,
`formulaband.jsonl` and `weight.md` involve no search and are expected to be the committed ones, wall times aside:
the draws of the band from the formula confidence set are seeded by the run's identity (§3.4). After a rerun of the
Phase 12 searches they change with the new fronts, picks and selections, except the sieve band itself and its
coverage of the law, which depend on the data only. The repeated searches are stochastic by
design: a rerun gives other fronts, and the shares of `phase13/reruns.md` reproduce in distribution.
`phase13/fullset.jsonl`, `conditions.jsonl`, `unguarded.jsonl` and `guards.md` involve no search either and are
expected to be the committed ones with the committed records of Phase 12 in place: the proposals of
`phase13_fullset.py` are seeded by the run's identity. `phase13/union.jsonl` is the committed one only with the
committed `phase13/reruns.jsonl` in place; after a rerun of the repeated searches it reproduces in distribution.

**The second evaluation (README §12.13).** Its laws, settings and seeds are fixed by `phase14/laws.json` and by the
specification in `phase14.py`; its searches are not seeded. A rerun therefore gives other counts in every table of
`phase14/summary.md`, and its shares reproduce in distribution. The errors of the two sieve estimates and the
coverage and width of the sieve band depend on the data only and must match.

**The third evaluation (README §12.14).** Its laws, settings and seeds are fixed by `phase15/laws.json` and by the
specification in `phase15.py`; its searches are not seeded. A rerun therefore gives other selected formulas, and
with them other verdicts and other deviations: the counts of every table of `phase15/summary.md` and of
`paper/sections/third-results.tex` reproduce in distribution. The error of the sieve curve (`error.sieve` in
`analysis.jsonl`) and the first-stage F depend on the data only and must match. Given the records, the analysis,
the report and the tables are deterministic. The exploration (`phase15/exploration.md`) and the check on ENIGH
(`phase15/enigh_check.md`) involve no search and are deterministic given the records they read: with the committed
`phase12/arms.jsonl`, `phase14/arms.jsonl` and `phase12/apps_enigh.jsonl` in place they must be the committed files,
and after a rerun of the searches of Phases 12 and 14 the exploration changes with the new selections. The ENIGH
selections of `phase12/apps_enigh.jsonl` come from the saved searches of Phase 10, so the check on ENIGH changes
only if those searches are run again.

**The fourth evaluation (README §12.15).** Its laws are those of `phase15/laws.json`, and its cells and seeds are
fixed by the specification in `phase16.py`; its searches are not seeded. A rerun therefore gives other selected
formulas, and with them other verdicts and other deviations: the counts of every table of `phase16/summary.md` and
of `paper/sections/fourth-results.tex` reproduce in distribution. On the committed runs its first expectation
failed by one run (50 of the 53 runs concordant under the amended verdict within 0.2 sd, where 95% needed 51), so
a rerun can fall on either side of that mark. The error of the sieve curve (`error.sieve` in `analysis.jsonl`) and
the first-stage F depend on the data only and must match. Given the records, the analysis, the report and the
table are deterministic.

**The fifth evaluation (README §12.16).** Its laws, cells and seeds are fixed by `phase17/laws.json` and by the
specification in `phase17.py`; its searches are not seeded. A rerun therefore gives other selected formulas, and
with them other verdicts and other deviations: the counts of every table of `phase17/summary.md` and of the tables
of the record written from `analysis.jsonl` reproduce in distribution. On the committed runs both primary
expectations failed (301 of the 347 runs concordant under the amended verdict within 0.2 sd, where 90% needed 313;
a mean over laws of 71.7%, where 85% was expected), and so did the first part of the seventh (103 of 160 pairs of
searches within 0.1 sd of each other, where 70% needed 112); a rerun is expected to give counts near these and not
the same ones. The errors of the four baselines (`error.sieve`, `error.pen`, `error.kiv` and `error.cf` in
`analysis.jsonl`, with `error_fresh` and `error_deriv`) and the first-stage F depend on the data only and must
match. Given `runs.jsonl`, the scoring, the analysis, the report, the sensitivity study and the tables are
deterministic. The size study depends on no search: `size.jsonl` and `size.md` must match in any replication, up to
the last digits that a BLAS library can change. The sensitivity study follows the fronts, so after a rerun of the
searches its counts change with them; its default row must equal the counts of the rerun's own evaluation in the
cells `strong` and `D9`. Of the ENIGH functionals, the rows of all households change only if the searches of Phase
10 are run again, and the rows of the three compositions change with the three searches of `phase17_enigh.py --part
search`; the sample sizes, the quantiles of expenditure, the Working–Leser and quadratic estimates and the sieve
curve depend on the data only and must match.

**The sixth evaluation (README §12.17).** Its laws, cells and seeds are fixed by `phase18/laws.json` and by the
specification in `phase18.py`; none of its 2,560 searches is seeded. A rerun therefore gives other fronts, other
selected formulas and other verdicts for every candidate set but the templates alone: the counts of every table of
`phase18/summary.md`, the scoring of `expectations.md` and the table by seed reproduce in distribution. On the
committed runs one of the three primary expectations was met and two failed. P1 was met: the final procedure is
closer to the law than the templates alone in more runs than it is farther in 15 of the 20 laws outside the class
(12 were needed), with median errors 0.295 against 0.512. P2 failed: the amended verdict outside the class is
positive in 56 runs, of which 43 are within 0.2 sd (76.8%, where 80% needed 45); the mean over the nine laws with a
positive verdict is 80.6%, above the 65% of its second part. P3 failed: the fallback rule has a median error of
0.260 against 0.251 for the penalized sieve, and 126 runs within 0.2 against 132. Of the twelve secondary
expectations seven were met, one failed (with the true form inserted, it is selected in 64 of 128 runs, where 80%
was expected) and four cannot be decided from their wording (§8). P2 rests on 56 runs in nine laws and is three runs
from its threshold, so a rerun can fall on either side of it; the table by seed shows its first part failing in
seeds 600 to 602 and holding in 603. The selection of the templates alone (`b`) involves no search: its errors and
verdicts, the errors of the six baselines and the first-stage F depend on the data only and must match. Given
`runs.jsonl`, the scoring, the analysis, the report, the stable check and the scoring of the expectations are
deterministic. With the stable check one amended verdict of the final procedure changes, to withheld, inside the
class, and no expectation changes; after a rerun the number of verdicts that change is another one.

**The numerical audits (README §12.18).** They run no search, so with the committed records of Phase 17 in place
`audit.jsonl`, `stat_sets.jsonl` and `fullset.jsonl` are expected to be the committed rows, wall times aside; after
a rerun of the searches of Phase 17 the 216 runs have other fronts and the counts change with them (on the committed
runs: the search of the report stops more than 0.1 above the minimum for 885 of 4,035 forms, 22%; 21 forms enter
the set and none leaves; the verdict changes in 6 of 215 runs; the positive verdicts are right in 87 of 125 before
and 87 of 124 after). The size and power study of `phase19_stat.py` reads no record and is seeded: `stat_size.jsonl`
and Part 2 of `stat.md` must match in any replication, up to the last digits that a BLAS library can change.

**The robustness of the applications (README §12.19).** The weighted search and the five repeated searches on the
survey sample are stochastic, so after a rerun the weighted front, the five fronts, the pooled set and everything
computed from them (`weighted.md`, `stability.md`, the rows `envp` of `uncertainty.md`, the figure) change with
them; on the committed runs the five searches do not select the same formula, which is what that analysis reports.
The exclusion runs and the rows `env` of the uncertainty analysis follow the fronts of `phase17/enigh_use.json`,
and the orange-juice and rank analyses the saved records of Phases 4, 5, 11 and 12: they change only if those
searches are run again. The sample sizes, the quantiles, the alternative estimates (`alt`) and the sieve rows
(`sievej`) depend on the data only and must match.

**The re-analysis (README §12.20) and the stable check (README §12.21).** Both are deterministic given the records
of Phases 12 to 17: with the committed records they are expected to give the committed files, and after a rerun of
the searches their counts change with the selections. What does not depend on a search in the re-analysis is the
selection of the templates alone, its errors and its report (`tplreport.jsonl`, and the columns of the templates in
`metrics.jsonl`), which must match. In the stable check the difference between the deviation as coded and the
stable one depends on the selected formula, so the list of verdicts that change (1, 1 and 4 in Phases 15, 16 and
17 on the committed records) is not expected to be the same list after a rerun.

**The replication of the sixth evaluation (README §12.22).** Its laws, cells and seed indices are fixed by
`phase18/laws.json` and by the specification in `phase24.py`, and its samples by the derived seeds, so the check of
the draws, the errors of the templates alone (`b`) and of the five baselines, the elasticities of the law and the
first-stage F depend on the data only and must match. Its 3,456 searches are given a seed but run multithreaded, so
the fronts, the selections of every other candidate set and the verdicts change in a rerun, and the counts of
`phase24/summary.md` and the scoring of `expectations.md` reproduce in distribution. On the committed runs five of
the six expectations were met. R2 failed in its second part: the penalized sieve is closer to the law than `p3` in
412 of 720 runs outside the class (57.2%, where at least 60% was expected); its first part held (88 of 109 amended
positive verdicts within 0.2, 80.7%, in the range of 65% to 85%). Three parts hold with little to spare: R1 (15 laws
against a threshold of 14), R3 (median errors 0.295 for the fallback rule and 0.291 for the penalized sieve, where
the rule was expected not to be lower) and the second part of R4 (176 of 181 positive verdicts inside the class
within 0.2, 97.2%, against at least 95%). Given `runs.jsonl`, the scoring, the analysis, the report and the scoring
of the expectations are deterministic.

**The evaluations over d and n and over the strength of the instruments (README §12.23, §12.24).** Their laws are
fixed by `phase26/laws.json` (restore the committed file before the chain draws it, §5.4 step 20), their cells and
seed indices by the specifications in `phase26.py` and `phase27.py`, and their samples by the hashed seeds, so the
checks of the draws, the errors of the arms T and LT (which involve no search), of the oracle and of every baseline,
and the first-stage F depend on the data only and must match. Their searches are given a seed but run
multithreaded, so the fronts, the selections of P, ST and O and their verdicts change in a rerun, and the counts of
the summaries and the scoring of the expectations reproduce in distribution. On the committed runs E3 and E7
of Phase 26 and W5 of Phase 27 were met and the other eleven were not. Three parts were decided by a small margin
and may fall the other way in a rerun: part (a) of E6 (the control-function spline closer than P in 311 of 540
samples, 57.6%, against a bar of 60%; the other two parts held, so E6 would then be met), and in W1 the comparisons
of P with the sieve, the penalized sieve and RKHS minimax (closer in 103, 99 and 98 of 144 samples against a bar of
70%, 101 samples; W1 stays not met either way, P being closer than the control-function spline in 14 of 144). Given
`runs.jsonl` and the fronts in `search_cache/`, the scoring, the analysis, the reports, the figures, the scoring of
the expectations and the tables are deterministic.

**The Engel curves with two regressors (README §12.25).** The sample, the halves, the instruments, the first-stage
R² (0.482), the median point and the interior box, the templates and the arms T and LT (which involve no search), the
baselines, the Working–Leser and translog forms by 2SLS and their functionals and hold-out statistics depend on the
data only and must match. Its 72 searches are given a seed but run multithreaded, so a rerun gives other fronts, and
with them possibly other selections of P and ST, other sets of forms not rejected and other ranges: the selection
for food at home (S 32.0 against 51.0) and for food away from home (49.8, near the critical value) and the hold-out
of food at home (45.5 against 45.0 in one direction) can come out on either side of their critical values. Given
`runs.jsonl` and the fronts in `phase28/search_cache/`, the report, the forms not rejected, the analysis, the summary,
the tables and the figure are deterministic.

**The candidate records and the tests of the distance rule (README §12.26, §12.27, §12.28).** The candidate records of
Phase 29 are a function of the run and analysis records of Phases 26 and 27 and of their samples: on the committed
records they must match, and on the records of a rerun they change with the fronts, as do the tables that
`phase29_rules.py` prints and `phase30/exploratory.md`. The samples of Phase 30 are fixed by the hashed seeds, so
the check of the draws, the errors of the control-function spline, of the sieve and of the oracle, and the arms T
and LT depend on the data only and must match. Its searches are given a seed but run multithreaded, so the
candidates, both selections and the verdict change in a rerun, and the counts of the summary and the scoring of the
expectations reproduce in distribution. On the committed runs all seven expectations were met. Two parts were
decided by a small margin and may fall the other way in a rerun, in which case C3 would not be met: the formula
closer than the spline in 39 of the 54 listed-law samples at d ≥ 2 with a positive verdict (38 were needed for
70%), and its median error there 0.037 against a bar of 0.6 × 0.064 = 0.038. The others have more room: C1 168 of
171 and 157 of 158 against 90% and 95%; C2 0 of 144 against at most 5%; C4 54 of 144 and 60 of 72 against 25% and
75%; C5 191 against twice 34; C7 578 of 648 against 85% (551); in C6 the closest of the four comparisons is 0.130
against 0.150. Given `runs.jsonl` and the fronts in `phase30/search_cache/`, the analysis, the candidate records,
the summary and the scoring of the expectations are deterministic.
The same holds for Phase 31: its samples, its check of the draws, the errors of the spline, of the sieve and of the
oracle and the arms T and LT depend on the data only and must match; its candidates, both selections and the
verdict change with the searches, and its counts reproduce in distribution. On the committed runs four of its five
expectations were met. H3 was decided by one sample (the distance selection closer than the original in 33 samples
of groups A and B and farther in 32, where more farther than closer had been expected) and may fall the other way
in a rerun. H4 has little room: 11 of 72 against at least 10%, that is 8. The others have more: H1 11 of 11 against
90%, though one positive verdict farther than 0.2 among 11 would leave 91%; H2 0 of 72 against at most 5%; H5 62 of
72 against 70% (51). Given `runs.jsonl` and the fronts in `phase31/search_cache/`, the analysis, the candidate
records, the summary and the scoring of the expectations are deterministic.
Phase 32 is a function of the run records of Phase 28 and of the data: given `phase28/runs.jsonl` it uses no
unseeded randomness (the first step is refitted with the recorded work seed) and its records and summary must
match. After a rerun of the searches of Phase 28 the candidates change, and with them possibly every statement of
README §12.29; several are near a threshold on the committed runs: for food at home the formula is 0.076 from the
spline against a bound of 0.1 on all households, and on the halves its J test rejects with p = 0.047 and 0.004.

**The exploration and the test of the extended first step (README §12.30, §12.31).** Phase 33 is a function of the
candidate records of Phases 29, 30 and 31 and of their samples. Its diagnostics, its extended control functions
and its 756 exploratory draws use the data only and must match; the distances of the candidates, the constants
that the even half chooses and every table of rules change with the fronts of a rerun of those phases. It is an
exploration, and no number of it is a result to be reproduced. In Phase 34 the samples are fixed by the hashed
seeds, and Part N runs no search: the check of the draws, the 3,240 records of `partN.jsonl` and the expectations
N1 to N6 must match. In Part F the first step, the test LM2 and the extended control function of each sample use
the data only and must match (LM2 rejects in 214, 184 and 4 of the 216 samples of the three cells); the
candidates, both selections, the distance verdict and therefore the samples in which the rule reports a formula
change with the searches, and the counts of the summary and the scoring of F1 to F7 reproduce in distribution. On
the committed runs all thirteen expectations were met. Those of Part F have room: F1 211 of 216 against 90%
(195); F2 a median of 0.090 against 0.75 × 0.178 = 0.134, and 0.088 of the gap recovered against a bar of 0.044;
F3 0 of 72 against at most 5%, and 0.139 against 0.200; F4 4 of 216 against at most 8% (17), with the medians
0.102, 0.102 and 0.098 against bars of 0.107 and 0.118; F5 35 of 36 against 90% (33); F7 0.086 against 0.106. F6,
the stated shortfall, is 42 samples farther against 23 closer, and compares the reported estimate with the formula
P selects, which a search can change. Given `runs.jsonl` and the fronts in `phase34/search_cache/`, the analysis,
the candidate records with their extension, the summary and the scoring of the expectations are deterministic.

**The extended first step on the Engel curves, after the fact (README §12.32).** Phase 35 is a function of the
survey file, of `phase28/runs.jsonl`, of `phase32/records.jsonl` and of seeds, and uses no search and no unseeded
randomness: the check of the structure, the 1,200 draws of the calibration, the 320 samples of the toy design and
the 24 records of the application must match up to rounding, and the two summaries with them. That was not checked
by a second run. After a rerun of the searches of Phase 28 the first step of each run is the same (it is refitted
with the recorded work seed, and a rerun of Phase 28 derives the same seeds), and so are the statistic LM2, its
p-value, x2, its functionals, its hold-out statistic and the whole calibration, none of which uses a formula; what
changes is what uses the candidates: the report R3 where the distance verdict is positive (food at home on all
households on the committed runs) and the distances of x2 from the two selected formulas. Three of the 24
statistics are near the threshold of the rule, 23.5 for chi-square with 4 degrees of freedom at 1e-4: food at home
on all households at 21.4, not a rejection, and public transport on all households and energy on the first half
at 25.9 each, rejections. These are fixed by the data and the seeds, so a rerun does not move them; a change in
the numerical libraries could, by a little. Nothing in this phase is a result to be reproduced as a test: it was
not specified in advance, the reading rule and the adapted form were fixed with the results of the application's
earlier analysis known, and the order in which its parts were run and committed is recorded in the two commits
and cannot be reproduced.

**The explorations on used samples (README §12.33).** Phase 36 has no search, so on the committed records of the
earlier phases its records should match up to rounding, in another order of the rows for `split.jsonl`, and its
reports with them; that was not checked by a second run. After a rerun of the searches of Phases 17, 18, 24, 26, 27,
30, 31 and 34 the strength statistics, the check of the variance formula and the split-sample intervals of the listed
candidates are the same on the same laws, and the rest reproduces in distribution: the share of listed samples in
which a search formula displaces the true form, the counts of the rules on the odd half and the verdicts of the
distance rule on the one-regressor samples. The constants of a family are the best of a grid on the even half, where
several settings are close, so a rerun can choose others. Nothing in this phase is a result to be reproduced as a
test. On the application, the check of the condition, the sieve on the moments alone and their hold-out
(`check.jsonl`) use the first step and the data and no formula of a search, so after a rerun of the searches of
Phase 28 they should match up to rounding; P's own J test and the column `F3` follow the formulas of that rerun, and so
do the distances and the constants of `distance.jsonl` and `constants_boot.jsonl`, which are those of the selected
formulas. Neither was checked by a second run. The survey weights (`weights.jsonl`) use the first step at the
tuning of the record, the data and seeded resamples, and no formula of a search but the reported one, whose two
averages are given, so they should match up to rounding; that was not checked by a second run either.

**The evaluation of the procedure built on the control function (README §12.34).** In Phase 37 the samples are fixed
by the hashed seeds, so the check of the draws must match, and so must the failure of the one sample without records
(d = 1, law a4, `hfs`, seed index 2), which comes from its data. The first step, the spline, the sieves and the other
baselines, the adaptive sieve, the true form estimated as in F and L, whose candidates are the library forms and the
templates only, use the data and seeds and no search, and should match up to rounding. The searches are not
reproducible (§3.4), so the candidates of F and of P, the selected and reported formulas and the distance rule
change, and the counts of the summary and the scoring of E1 to E10 reproduce in distribution. On the committed run
all ten were met, with this room (bars computed from the rounded medians): E1 222 of 270 against at least 176, and
0.072 against about 0.087; E2 188 of 270 against 135, and 0.065 against about 0.141; E3 24 of 270 against at most
40, and 0.134 against about 0.141; E4 420 of 482 against at least 410; E5 0.040 and 0.062 against bars of about 0.062
and 0.123; E6 with the least room for laws on no list with three regressors, 0.203 against 0.247; E7 706 against 104
and 422 against 75; E8 14 and 17 of 540 against at most 43; E9 469 of 509 against at least 459 and 298 of 349 against
280; E10 3 of 161 against at most 16. The post hoc intervals over laws (`posthoc.md`) cross the threshold for seven
parts: the ratio of E1, the share of E3, E4, E6 for listed laws with one regressor and for laws on no list with three,
and both parts of E9. Given `runs.jsonl` and the fronts in `phase37/search_cache/`, the analysis, the candidate and
formula records, the summary and the scoring are expected to be deterministic; that was not checked by a second run.
Of the sections of `posthoc.md` added later, section 5 draws the samples again and should match exactly; section 6
reproduces as the summary does (the spline and the baselines up to rounding, F and P in distribution); and section 7
reads development records of Phase 36 and the analysis records of Phases 26 and 34, none of Phase 37. The check at n = 32,000 (`checkn.jsonl`) draws its own samples from
hashed seeds and uses no search, so it should match up to rounding; that was not checked by a second run. The results
by signal-to-noise (`snr.md`) are a function of the laws and of the records and reproduce as the summary does. The
development (`phase37/cfdev/`) draws the samples again and uses the fronts of the committed run: on the committed
records it should match up to rounding, which was not checked by a second run; after a rerun of the searches F and the
average of the candidates follow the new fronts, while what uses no formula of a search (the first step and its
intervals, the check, LM2, the regressions with the control function, the templates alone and the formula that
ignores the endogeneity) should match up to rounding.

**The second evaluation of that procedure, with the check of its condition (README §12.35).** In Phase 38 the samples
are fixed by the hashed seeds, so the check of the draws must match, and so must the failure of the one sample
without all its records (d = 2, law a4, `hfs5`, seed index 0), which comes from its data and its law: the run step
exits with code 1 after trying it twice, the chain continues, and the analysis and the tables are of 791 samples
(§5.4, step 32). The first step, the spline with its intervals, the check of the condition, the sieves and the
other baselines, the regressions with the control function, the true form and L use the data and seeds and no
search, and should match up to rounding. The searches are not reproducible (§3.4), so the candidates of F, of P and
of H, the formulas reported, what F3 reports where it falls back on P and the average of the candidates change,
and the counts of the summary and the scoring of E1 to E14 reproduce in distribution. On the committed run seven
are met and seven are not, several by a small margin (bars computed from the rounded figures of
`expectations.md`). Met: E2 (73 of 108 against at least 49; 0.141 against about 0.243), E6 (99 of 107 against at
least 75), E7 (70 against 13; 0.225 against about 0.231, and 0.142 against about 0.151), E8 (0.199 against about
0.207), E12 (200 of 235, which is the smallest count that meets it), E13 (120 of 133 against at least 114; 51 of 72
against at least 40) and E14 (185 against 31, 196 against 18, 124 against 60). Not met: E1 (the median, 0.148
against about 0.128, and the cell `weak`, 0.260 against about 0.233), E3 (20 of 108 against at most 16), E4 (52 of
64 against at least 55, 52 of 76 against 54, 29 of 69 against 35), E5 (12 of 108 in `weak` against at most 10), E9
(14 of 108 in `hfs2` against at most 10; 7 of 72 in `inter`, which is the largest count that meets its part), E10
(13 and 7 of 36 against at most 5) and E11 (156 of 190 against at least 168; 132 of 173 against 135). A rerun can
therefore change the outcome of the expectations with little room, E12, E7 and E8 among those met and E3, E5 and
E11 for laws on no list among those not met, without contradicting the committed run; the intervals over laws of
Table S26 of the supplement cross the threshold for most parts. Given the records of the run and the fronts in
`phase38/search_cache/`, the analysis, the summary, the scoring and the tables are expected to be deterministic;
that was not checked by a second run.

**Known to be fragile**: cells reported at 0% or 100% with 12 seeds can show one success or failure; the selected
formula in an application can change among near-duplicates (README §12.5 reports the picks together with the
confidence set for that reason).

### 5.8 Build the paper

`paper/` holds four documents in two pairs: the paper (`main.tex`) and its supplement (`supplement.tex`), and the record
of the earlier evaluations (`record.tex`) and its supplement (`record-supplement.tex`). The two documents of a pair
refer to each other's sections, tables and results (package `xr-hyper`: `main.tex` reads `supplement.aux` and the
other way round, and likewise `record.tex` and `record-supplement.tex`), so each is compiled after the other's `.aux`
file exists. The build scripts do this for each pair in turn: one pass of `pdflatex` on each, `bibtex` on each, then
three more passes on each.

```
& paper\build.cmd          # Windows, from PowerShell at the repository root (MiKTeX); from cmd.exe: paper\build.cmd
bash paper/build.sh        # POSIX shells and Git Bash
```

Both write `paper/main.pdf` (35 pages), `paper/supplement.pdf` (113 pages), `paper/record.pdf` (72 pages) and
`paper/record-supplement.pdf` (176 pages) and the log `paper/build.log`; `build.cmd` took 81 and 111 seconds in two builds on 21 December.
The scripts were written for MiKTeX on Windows and add a per-user MiKTeX installation to the path if `pdflatex` is not
already on it; any TeX distribution with `pdflatex`, `bibtex` and the packages of `paper/preamble.tex` should do,
which was not tried. On failure the scripts stop at the first error and name the logs. After a build, check that
the modification time of the PDF files has changed before reading the result. The four documents share
`preamble.tex`, `references.bib`, `paper/tables/` and `paper/figures/`, so a table script changes the document that
inputs its file and none other.

*The paper and its supplement* (sources `paper/sections/cf-*.tex`). In `paper/tables/`: `phase44_tables.py` writes the 22 files `p44_*.tex` that are not `p44_main_*.tex` (34 tables) and, in `paper/figures/`, `p44_ratio.pdf`, `p44_cover.pdf` and `p44_ratio_n.pdf`; `phase44_main_tables.py` writes `p44_main_ratio.tex`, `p44_main_search.tex`, `p44_main_cover.tex`, `p44_main_size.tex` from them; `phase36_enigh_table.py` writes `app_main.tex`, `supp_app.tex`; `phase37_cfdev_tables.py` writes `supp_cfdev_baselines.tex`, `supp_cfdev_intervals.tex`, `supp_cfdev_check.tex`; `phase37_posthoc.py` writes `supp_new_posthoc.tex`; `phase37_snr.py` writes `supp_snr.tex`; `phase37_tables.py` writes `supp_new_laws.tex`; `phase37_tables_971.py` writes `new_main.tex`, `new_expectations.tex`, `new_rivals.tex`, `new_coverage.tex`, `supp_new_bylaw.tex`; `phase38_tables.py` writes `second_expectations.tex`, `second_main.tex`, `second_verdicts.tex`, `second_coverage.tex`, `supp_second_laws.tex`, `supp_second_rivals.tex`, `supp_second_byd.tex`, `supp_second_split.tex`, `supp_second_points.tex`, `supp_second_lawci.tex`; `phase39_tables.py` writes `engel_main.tex`, `supp_engel_units.tex`, `supp_engel_elast.tex`, `supp_engel_quartiles.tex`, `supp_engel_textbook.tex`, `supp_engel_halves.tex`, `supp_engel_split.tex`, `engel_expectations.tex`; `phase40_region_tables.py` writes `region_main.tex`; `phase40_size_tables.py` writes `size_main.tex`, `size_forms.tex`, `size_power.tex`, `size_fail.tex`; `phase40_tables.py` writes `dev_main.tex`, `dev_cover.tex`; `phase41_tables.py` writes `calib_error.tex`, `calib_cover.tex`, `engel2_main.tex`, `engel2_units.tex`, `calib_elast.tex`, `calib_tests.tex`, `calib_intervals.tex`, `calib_variants.tex`; and `phase37_figures.py` writes `paper/figures/new_curve_d.pdf` and `new_curve_n.pdf`. The supplement no longer prints `app_main.tex`, `supp_app.tex`, the three `supp_cfdev_*.tex`, `supp_new_posthoc.tex`, `supp_engel_units.tex`, `supp_engel_elast.tex`, `supp_engel_quartiles.tex`, `supp_engel_textbook.tex` and `supp_engel_split.tex`; `phase42_tables.py` writes the nine `multi_*.tex`. The number of each table is in the map of §7. `phase41_tables.py` reads `phase41/mc.jsonl`, which is restored from the committed `mc.jsonl.gz` (§5.4, step 35). The paper is built after them. The tables that no script writes are set by hand: the two tables of expectations with their outcomes (`tab:calib-expectations`, `tab:engel2-expectations`, in `cf-supp-calibrated.tex`), the constants (`tab:cf-constants`, `paper/tables/cf_constants.tex`), the table of the searches run again (`tab:seeds`, in `cf-supp-evaluation.tex`) and the replication table (`tab:replication`, in `cf-supp-replication.tex`). The numbers in the text of the two documents that are not in a table were set by hand (§6.1).

*The record and its supplement.* `phase12_tables.py` writes the
rows of the tables of the first evaluation between markers in the sources of the record (§4.2), `phase14_tables.py` writes
`paper/sections/second-laws.tex` and `second-newlaws.tex` (and the result tables `second-results.tex`,
`second-secondary.tex` and `second-new.tex`), `phase15_tables.py` writes
`paper/sections/third-laws.tex` and `third-results.tex`, `phase16_tables.py` writes
`paper/sections/fourth-results.tex`, `phase17_tables.py` writes the eight files `paper/sections/fifth-*.tex`,
`phase28_tables.py` writes the six tables of Phase 28 (`paper/tables/enigh2_main.tex` and `supp_enigh2_*.tex`,
which `applications-main.tex` and `supp-applications.tex` input) and `phase26_tables.py` the tables of Phases 26
and 27 (four `paper/tables/curves_*.tex` and `curve_pi.tex`, which `paper/sections/curves.tex` inputs, and the nine
`supp_curves_*.tex`, which `supp-curves.tex` inputs), `phase36_arms_table.py` writes a fifth, `curves_arms.tex`, for the
same section, and `phase36_strength_table.py` writes `paper/tables/supp_strength.tex`, which `appendix-tables.tex`
inputs, so the record is built after them; the figure
`paper/figures/enigh_food_forms.pdf` (Figure S6 of the record supplement) is written by `phase20_figure.py --part figure`,
`paper/figures/enigh_food.pdf` (Figure S5 of the record supplement) by `phase11_checks.py --part figure` and
`paper/figures/enigh2_food.pdf` (Figure S7 of the record supplement) by `phase28_figure.py`. The figures of Phases 26 and
27 are drawn by `phase26.py --part figures` and `phase27.py --part figures` into `experiments/phase26/figures/` and
`experiments/phase27/figures/`, which the repository does not hold, and no script copies them: the eight files were
copied by hand to `paper/figures/`, where they are committed, and after a rerun they are copied again before the
build. The record includes `curve_n_error.pdf`, `curve_d_error.pdf` and `curve_pi_error.pdf` (its Figures 1 to 3)
and the record supplement `curve_n_deriv.pdf` and `curve_d_deriv.pdf` (its Figures S1 and S2); `curve_pi_deriv.pdf`,
`curve_pi_elast_rms.pdf` and `curve_pi_verdict.pdf` are in neither. No script writes
the tables of Phases 18 to 22, 24, 30, 31 and 34 into the sources: the four tables of `paper/sections/amendment.tex`
(Tables 7 and 8 of the record, from `phase30/expectations.md` and `phase30/summary.md`, Table 9, from
`phase31/expectations.md`, and Table 10, from `phase34/expectations.md`), the tables of `paper/sections/evaluations-d1.tex`,
`supp-sixth-full.tex`, `supp-sixth.tex`, `supp-reanalysis.tex`, `supp-theory-main.tex` and the earlier tables of the
applications were set by hand from the summaries named in §6.1, so after a rerun they keep the committed numbers
until they are edited.

Commit hashes in the sources are
written with the macro `\commit` of `paper/preamble.tex`; `paper/make_review_copies.py` writes the sources of the
anonymous review copies of the paper and its supplement, in which that macro prints no hash (§4.2).

---

## 6. Tables and figures: where each one comes from

README §12 quotes the summaries; the summaries are written from the run records; the records are written by the
search and analysis scripts. Section numbers refer to the Markdown files unless a row says "the paper"
(`paper/main.tex`), "the supplement" of the paper (`paper/supplement.tex`, numbered with an S), "the record"
(`paper/record.tex`) or "the record supplement" (`paper/record-supplement.tex`, numbered with an S). The paper and its
supplement report README §12.34, §12.35 and the parts of §12.33 on the procedure built on the control function; the record and
its supplement report §12.1 to §12.33 otherwise. Their sections quote the same summaries as the README sections named
in each row; §6.1 lists the tables and figures of the four documents by their numbers there, and §6.2 the numbering
of their results. Selection rule: the rows for
README §12.1 and §12.2 use the two-step statistic with BIC and no structure term (`OLD_RULE`); the rerun of those
two experiments (README §12.10; Tables S67 and S68 of the record supplement) reports that rule and the pilot robust weight side by
side; every other row uses the pilot robust weight.

| Reported in | Produced by | From | Source records |
|---|---|---|---|
| README §12.1, table "Law, setting …" and the text | `phase2_report.py` → `phase2/summary.md` (per-cell sections, "Symbolic IV outcomes", "Sensitivity to K and C") | | `phase2/runs.jsonl` ← `phase2.py` |
| README §12.2, table "Cell, f₀, Symbolic IV, …" | `phase3_report.py` → `phase3/summary.md` ("Headline" and per-cell sections) | | `phase3/runs-0.jsonl`, `runs-1.jsonl` ← `phase3.py` |
| README §12.3, breadth table "Law, D1 … D5" | `phase4_report.py` → `phase4/summary.md` §1 | `phase4/analysis.jsonl` ← `phase4_analysis.py` | `phase4/runs-breadth-*.jsonl`, `runs-headline-0.jsonl` ← `phase4.py` |
| README §12.3, table "Rule × candidate set" and the coverage/beaters text | `phase4/summary.md` §2 and §3 | same | same |
| README §12.3, figure `fig_nscale` | `phase4_report.py` → `phase4/summary.md` §4 and `fig_nscale_{light,dark}.png` | same | `runs-nscale-*.jsonl`, the n-scaling cells of `runs-headline-0.jsonl` |
| README §12.3, operator ablation and control-function paragraphs | `phase4/summary.md` §5 and §6 | same | `runs-nomax-*.jsonl`, `runs-cf-*.jsonl` |
| README §12.3, figure `fig_separation`; THEORY §7 table and §7.1 | `phase4_report.py` → `phase4/summary.md` §7 and `fig_separation_{light,dark}.png` | `phase4/separation.json` ← `phase4_analysis.py --separation` | `phase4/analysis.jsonl` |
| README §12.4, table "Constants covered, f(median), elasticity, J rejects, AR covers"; THEORY §7.1 | `phase5_report.py` → `phase5/summary.md` §1 | `phase5/inference.jsonl` ← `phase5_inference.py` | Phase 4 breadth fronts and analysis |
| README §12.4 and THEORY §7.1, split-sample selection (Corollary 2.3) | `phase5/summary.md` §2 | `phase5/split.jsonl` ← `phase5_split.py` | Phase 4 n-scaling fronts |
| README §12.4, table "Runs, flagged, true form in the confidence set"; THEORY §3.2 (Proposition 5(b) count) and §7.1 | `phase5/summary.md` §3 | `phase5/identification.jsonl` ← `phase5_identification.py` | Phase 4 breadth and headline fronts and analysis |
| THEORY §5, "Checked in the data" | `phase5_discrete.py` → `phase5/discrete.md` | | simulated, seed 0 |
| README §12.5, table "Environment, Law, …" and the four bullets | `phase6_simulated.py --part report` → `phase6/summary.md` | `phase6/analysis.jsonl` ← `--part analyze` | `phase6/runs-0.jsonl` ← `--part search` |
| README §12.5, Engel table and bullets | `phase6_engel.py` → `phase6/engel.md`, `engel.json`; the planted-share sentence ← `--synthetic` → `engel_synthetic.md` | | `data/engel95.csv` |
| README §12.5, Angrist–Krueger bullets | `phase6_ak.py` → `phase6/ak.md`, `ak.json` | | `data/ak91.dta` |
| README §12.6, table "Cell, Law, Base, Base + templates, Large, Large + templates" and the findings; THEORY §7 table (last row) | `phase7_budget.py --part report` → `phase7/budget.md` §1–4 | `phase7/analysis.jsonl` ← `--part analyze` | `phase7/runs-budget.jsonl` ← `--part search`; Phase 4 and 6 fronts for the base arms |
| README §12.7, table "Runs, Statistic, BIC, BIC + structure, …" and the paired counts; the record supplement's Table S71 ("Form recovery under five selection statistics", `tab:statistic`); THEORY §7.1, the versions of the statistic on the same candidates | `phase8_commonscale.py --report` → `phase8/summary.md` §1 (check against Phase 4), §2 (the four groups of runs), §3–§5 (by candidate set, by cell, n-scaling cells), §6 (the sieve scale) | `phase8/commonscale.jsonl` ← `phase8_commonscale.py --workers 8` (1 h 46 min on 8 workers, resumable) | Phase 4 fronts with n ≤ 10,000; `phase4/analysis.jsonl` for §1 |
| README §12.7, tables by h (heteroskedastic errors); the heteroskedastic design in the record supplement's Table S71; THEORY §7.1 | `phase8_hetero.py --part report` → `phase8/hetero.md` | `phase8/hetero.jsonl` ← `--part analyze`. The paired counts between statistics quoted in README §12.7 and THEORY §7.1 are not printed in `hetero.md`; they are counts over the rows of `hetero.jsonl` (per run, which statistic's BIC + structure selection has the true form) | `phase8/runs-hetero.jsonl` ← `--part search --limit 360` |
| README §12.7, point 5 (table of λ₋ / λ₊ / ratio by h); the record supplement's paragraph on the measured event of the finite-sample bound for the pilot weight, in its Section S19.4 (`sec:mc-statistic`); THEORY §7.1 (the bullet on the measured event), the remark after Corollary 2.5 and §8 | `phase8_sandwich.py` → `phase8/sandwich.md`: the "all" rows of the sections on the pilot weight against its limit, the true errors and the second moment of the instruments; "in no run" is the column "Runs inside [0.67, 1.50]"; the range 0.13–0.88 is in the last section (h = 0, power law) | `phase8/sandwich.jsonl` ← the same command | simulated: seeds 0–29 of the 12 cells of the heteroskedastic design, and a population sample of 10⁶ draws per cell |
| README §12.4, §12.5 and §12.7, comparisons with the two-step selection ("4%" and "every weak-instrument run" for the diagnostic; the planted line on synthetic Engel data) | the summaries of the earlier analysis, which are in git history only: `git show 868b48b:experiments/phase5/summary.md` and `git show 868b48b:experiments/phase6/engel_synthetic.md` (the last commit with the two-step results) | | |
| README §12.8, every table and bullet; the record supplement's Section S18 ("Development experiments", `sec:mc`) | `phase9.py --part report` → `phase9/summary.md` §1–4 (the comparison with §12.4 on the 256 common runs also reads `phase5/identification.jsonl`) | `phase9/analysis.jsonl` ← `--part analyze` | `phase9/runs-*.jsonl` ← `--part search`; `phase4/runs-*.jsonl` (breadth grid) |
| README §12.9, the ENIGH table and bullets; the record supplement's Table S77 (`tab:enigh`) and Section S20.2 ("Engel curves on a larger survey", `sec:enigh`); the columns of the record's Table 12 (`tab:enigh-main`) on the pool and on the two textbook forms | `phase10_enigh.py` → `phase10/enigh.md`, `enigh.json`; the hold-out paragraph ← `--holdout` → `enigh_holdout.md`, `enigh_holdout.json` | | `data/enigh2022.csv` |
| README §12.9, the orange-juice bullets; the record supplement's Section S20.8 ("The shape of a demand curve when the instrument varies by week", `sec:oj`) | `phase10_oj.py --part report` → `phase10/summary.md` ← `runs.jsonl`, `independence.jsonl` | | `data/orangejuice_yx.csv` |
| README §12.10, the checks of the tests and of the selection; the record supplement's Figure S5 (drawn again after `phase12_apps.py`, with the method's selection) and, in the record supplement's Sections S20.2 and S20.8, the corrected hold-out statistics and the paragraphs on the critical value, the optimizer and the penalty | `phase11_checks.py --part report` → `phase11/checks.md` §1–5, `checks.json`; the figure ← `--part figure` → `paper/figures/enigh_food.pdf` | `phase11/parts/*.json` ← the other parts | `phase10/enigh.json`, `enigh_holdout.json`, `runs.jsonl`; `data/enigh2022.csv`, `data/orangejuice_yx.csv` |
| README §12.10, the table of candidate sets and its four points; the record supplement's Table S75 (`tab:arms`) and Section S19.10 ("The sources of candidates under the final rule", `sec:mc-arms`); the Wilson intervals in the record supplement's Tables S61 to S63 | `phase11_arms.py --part report` → `phase11/arms.md` §1 (arms: §1.2–1.5 rates, §1.6 paired counts, §1.7 the S test of the templates-only pick), §2 (intervals) and §3 (the templates with a specification test in place of the criterion: README's point 5 and the fourth comparison of Section S19.10) | `phase11/arms.jsonl` ← `--part compute` | the saved searches of Phase 9 (`phase9/runs-*.jsonl` and the Phase 4 breadth and headline fronts) |
| README §12.10, the calibrated simulation; the record supplement's Table S80 (`tab:enigh-sim`) and Section S20.3 ("A simulation calibrated to the survey", `sec:enigh-sim`) | `phase11_calibrated.py --report` → `phase11/calibrated.md` (Part A: the two rejection tables and the distribution of the statistics; Part B: the table by planted law and the list of runs). The counts that place the application's statistics among the replications (2, 128, 229, 1 and 0 of 500) and the statistic of c − log x on the survey (62.0) are not printed there; they are computed from `calibrated-A.jsonl` and from the data with the functions of the script | `phase11/calibrated-A.jsonl`, `calibrated-B.jsonl`, `population.json` ← `--part A`, `--part B` | `data/enigh2022.csv`, `phase10/enigh.json` |
| README §12.10, the first two experiments run again | `phase11_rerun_report.py` → `phase11/rerun.md` §1 (the two rules on the same candidates), §2 and §3 (the tables of README §12.1 and §12.2 under both rules), §4 (the rerun against the original runs under the old rule) | | `phase11/rerun-p2-*.jsonl`, `rerun-p3-*.jsonl` ← `phase11_rerun.py`; `phase2/runs.jsonl`, `phase3/runs-*.jsonl` |
| README §12.10, the second run of the orange-juice application and the exact count for the BIC term with the logarithm of the number of weeks | `phase11_oj.py --part report` → `phase11/oj.md` §1 (against the first run), §2 (the two BIC terms), §3 (the S tests with K and K − p) | `phase11/oj.jsonl` ← `--part run`; `phase10/runs.jsonl` | `data/orangejuice_yx.csv` |
| README §12.11, "Recovery of the form", "By law", the error table, the verdict table and their bullets; the record supplement's Section S6 ("Evaluation", `sec:conf`) with its Tables S19, S20 and S21 (`tab:conf-error`, `tab:conf-verdict`, `tab:conf-recovery`), the record supplement's Table S25 (by law, `tab:conf-laws`, in its Section S7.11), and the row of the first evaluation in the record's Table 11 (`tab:evaluations-d1`) | `phase12.py --part report` (`phase12_report.py`) → `phase12/summary.md` §1 (the random laws), §2 (recovery by group, design and law, with the paired tests), §3 (two regressors), §4 (exact form; coverage), §5 (errors), §6 (the menu with a test), §7 (the report), §8 (times and candidates). The rows that split the laws of the menu by instrument strength, the column "within 0.2 sd" and the counts of the first-stage-F comparison are not in `summary.md`: `phase12_tables.py` computes them from the same records and writes them into the record (`phase12/facts.json` has the counts quoted in the text) | `phase12/arms.jsonl` ← `phase12.py --part compute` | `phase12/runs.jsonl` ← `--part search`; `phase12/laws.json` ← `--part laws` |
| README §12.11, the decision; the record supplement's Section S6.1 (what was fixed in advance, with the rule) and Section S6.4 (the form, with the outcome of the rule) | `phase12/DECISION.md`: the rule, committed before the results (`4d5e124`), and the section "Outcome", added after them | `phase12/summary.md` §2 and §3 | same |
| README §12.11, inference without assuming the selected form; the record supplement's Section S7.12 (`sec:conf-inference`) with its Table S26 (`tab:conf-inference`), and the paragraph "Intervals" that summarizes it in the record supplement's Section S6.5 | `phase12_inference.py --report` → `phase12/inference.md`; the rows by instrument strength are added by `phase12_tables.py`; the coverage for the law's own form ← `phase12_oracle.py` → `phase12/oracle.md` | `phase12/inference.jsonl` ← `phase12_inference.py` | `phase12/arms.jsonl` (the selected formula of each run); simulated samples, seed + 100,000 |
| README §12.11, food at home across instrument sets and household sizes; the record supplement's Table S79 (`tab:enigh-bases`) | `phase12_enigh.py` → `phase12/enigh_bases.md`, `enigh_bases.json` | | `phase10/enigh.json` (the saved candidates), `data/enigh2022.csv` |
| README §12.11, the applications selected again; the record's Section 9.2 with Table 12 (the method's selections and verdicts, `tab:enigh-main`); in the record supplement, Table S78 (`tab:enigh-method`) and the sentences on "the candidates of the method" in Sections S20.1 to S20.9 | `phase12_apps.py --part report` → `phase12/apps.md` §1 (FES), §2 (ENIGH, with the full-sample food-at-home selection in full and the hold-out check), §3 (orange juice), §4 (Angrist–Krueger from the saved selection), §5 (the calibrated simulation); the second Angrist–Krueger run ← `phase12_ak.py` → `phase12/ak_method.md` | `phase12/apps_*.jsonl` ← `--part run`; `phase12/ak_method.json`, `ak_method_front.json` | `phase6/engel.json`, `phase6/ak.json`, `phase10/enigh.json`, `enigh_holdout.json`, `phase11/checks.json`, `phase11/oj.jsonl`, `calibrated-B.jsonl`; the four data files |
| README §12.12, the three outcomes kept apart; the record supplement's Table S24 (`tab:conf-decomp`) in its Section S7.8 (`sec:supp-first-decomp`) | `phase13_decomp.py` → `phase13/decomp.md` (the table and the four counts below it). The rows of the record supplement's table are copied from this file by hand | | `phase12/arms.jsonl` |
| README §12.12, the band; the record supplement's Section S8 ("Two bands for the function in the first evaluation", `sec:conf-band`, `paper/sections/supp-bands.tex`) and Table S27 (`tab:conf-band`); the paragraph "Bands" that summarizes the section at the end of the record supplement's Section S6.5 (`paper/sections/confirmatory.tex`) | `phase13_band.py --report` → `phase13/band.md` §1 (coverage of the law), §2 (widths and errors), §3 and §4 (the selected formulas and the band), §5 (the band at a larger J: the two variants). The rows of the record supplement's table are copied from this file by hand | `phase13/band.jsonl`, `band_Jplus2.jsonl`, `band_J10.jsonl` ← `phase13_band.py`, `--variant Jplus2`, `--variant J10` | `phase12/arms.jsonl` (the selected formulas and verdicts); simulated samples |
| README §12.12, the verdict with the untrimmed distance; the record supplement's Section S7.4 ("The verdict without trimming", `sec:supp-first-untrimmed`), the first of the "Three recomputations of the verdict" in the record supplement's Section S6.3, and the record's Section 3.4, where it says that the simulations report the untrimmed error next to the trimmed one | `phase13_untrimmed.py --report` → `phase13/untrimmed.md` §1 (the two verdicts), §2 and §3 (each against the truth), §4 (the 89 runs that change, by design), §5 (by group), §6 (the parts of the verdict) | `phase13/untrimmed.jsonl` ← `phase13_untrimmed.py --workers 2` | `phase12/arms.jsonl`; simulated samples |
| README §12.12, the selected form against its own fits; the entry of the record supplement's Table S5 (`tab:departures`, row "Agreement") that the reference refit is at most 0.07 from the S-minimizing fit of the selected form and at most 0.08 from the scored fit in the 371 concordant runs | `phase13_selfcheck.py --report` → `phase13/selfcheck.md` (the rows "Concordant, trimmed" of its two tables: largest distances 0.066 and 0.074) | `phase13/selfcheck.jsonl` ← `phase13_selfcheck.py --workers 2` | `phase12/arms.jsonl`; simulated samples |
| README §12.12, the report for the pool; the record supplement's Section S7.10 (`sec:supp-first-poolreport`) and the paragraph "The report with the larger candidate set" that summarizes it in the record supplement's Section S6.4 | `phase13_poolreport.py --report` → `phase13/poolreport.md` §1 (trimmed distance), §2 (untrimmed), §3 (against the method's verdict; the numbers of candidates). The method's median of 19 candidates is in `phase12/summary.md` §8 | `phase13/poolreport.jsonl` ← `phase13_poolreport.py --workers 2` | `phase12/arms.jsonl`; simulated samples |
| README §12.12, the squared-error search with its own pick; the record supplement's Table S22 (`tab:conf-plainsr`) in its Section S7.2 (`sec:supp-first-plainsr`), and the paragraph "Symbolic regression without instruments" that summarizes it in the record supplement's Section S6.2 | `phase13_plainsr.py` → `phase13/plainsr.md`. The rows of the record supplement's table are copied from this file by hand | `phase13/plainsr.jsonl` ← the same run of the script | `phase12/runs.jsonl` (`fronts.plain.pick`), `phase12/arms.jsonl`; simulated samples |
| README §12.12, the band from the formula confidence set; the record supplement's Table S28 (`tab:conf-formulaband`) and the text on it in its Section S8; the same paragraph of the record supplement's Section S6.5 | `phase13_formulaband.py --report` → `phase13/formulaband.md`. The rows of the record supplement's table are copied from this file by hand | `phase13/formulaband.jsonl` ← `phase13_formulaband.py --workers 2` | `phase12/arms.jsonl`; simulated samples |
| README §12.12, other weights of the structure term; the paragraph on the weight of the structure term in the record supplement's Section S1.12 (`sec:supp-tm-units`) | `phase13_weight.py` → `phase13/weight.md` | | `phase12/arms.jsonl` |
| README §12.12, the search repeated; the record supplement's Section S7.13 ("Repetitions of the search", `sec:conf-reruns`) and the paragraph of the same name that summarizes it in the record supplement's Section S6.5 | `phase13_reruns.py --report` → `phase13/reruns.md`. The two earlier measurements quoted in the record supplement's section: `phase11/rerun.md` §4 and §5 (the searches of 300 runs made twice) and `phase11/oj.md` §1 (the 22 orange-juice runs made twice) | `phase13/reruns.jsonl`, `reruns_arms.jsonl` ← `phase13_reruns.py --workers 2` | `phase12/arms.jsonl` (repetition 0); simulated samples |
| README §12.12, the verdict over the whole accepted set; the record supplement's Section S7.5 (`sec:supp-first-fullset`) with its Table S23, the table of thresholds (`tab:conf-threshold`), and the second of the "Three recomputations of the verdict" in the record supplement's Section S6.3 (`sec:conf-verdict`) | `phase13_fullset.py --report` → `phase13/fullset.md` §1 (the two verdicts, each against the truth, the reasons and the groups of runs), §2 (the event of the guarantee), §2b (the thresholds: the record supplement's table, whose rows are copied from this file by hand), §2c (concordant runs with one accepted form), §3 (the grid benchmark) | `phase13/fullset.jsonl` ← `phase13_fullset.py --workers 2` | `phase12/arms.jsonl`; simulated samples |
| README §12.12, the conditions of the theory on the runs; the measurements quoted in the record supplement's Table S5 (`tab:departures`); the report without the guards in the record supplement's Section S7.6 (`sec:supp-first-guards`), the third of the "Three recomputations of the verdict" in the record supplement's Section S6.3; the rates by law in the record supplement's Section S7.3 | `phase13_conditions.py --report` → `phase13/conditions.md` §1 (the pilot weight), §2 (poles and the envelope), §3 (oracle starts), §4 (the unguarded report), §5 (by law and with one law left out) | `phase13/conditions.jsonl` ← `--part conditions`; `phase13/unguarded.jsonl` ← `--part unguarded`; §5 from `phase12/arms.jsonl` | `phase12/arms.jsonl`; simulated samples |
| README §12.12, each guard removed alone; the numbers on it in the record supplement's Section S7.6 | `phase13_guards.py` → `phase13/guards.md` | | `phase13/unguarded.jsonl`, `phase12/arms.jsonl`; simulated samples |
| README §12.12, the candidates of four searches pooled; the last paragraph of the record supplement's Section S7.13 and the last sentence of the paragraph "Repetitions of the search" in the record supplement's Section S6.5 | `phase13_union.py --report` → `phase13/union.md` | `phase13/union.jsonl` ← `phase13_union.py --workers 2` | `phase12/runs.jsonl`, `phase13/reruns.jsonl` (the fronts); `phase12/arms.jsonl`, `phase13/reruns_arms.jsonl`; simulated samples |
| README §12.13, the second evaluation; the record supplement's Section S9 (`paper/sections/second.tex`, `sec:second`) and the record supplement's Section S10 (`paper/sections/supp-second.tex`, `sec:supp-second`); its result tables, Tables S30, S31 and S32 of the record supplement (`tab:second-results`, `tab:second-secondary`, `tab:second-new`) ← `phase14_tables.py` → `paper/sections/second-results.tex`, `second-secondary.tex`, `second-new.tex`, from `phase14/analysis.jsonl` | `phase14.py --part report` → `phase14/summary.md`; the two tables of the laws, Tables S29 and S95 of the record supplement (`tab:second-laws`, `tab:second-newlaws`) ← `phase14_tables.py` → `paper/sections/second-laws.tex`, `second-newlaws.tex` | `phase14/arms.jsonl` ← `--part run`; `phase14/analysis.jsonl` ← `--part analyse` | `phase14/runs.jsonl` ← `--part run`; `phase14/laws.json` ← `--part laws` |
| README §12.14, the third evaluation: the primary outcomes, the textbook laws, the method against the sieve, the amendment with the Wald test, the expectations; the record supplement's Sections S11.1 to S11.3 (`paper/sections/third.tex`, `sec:third`) and its Table S33 (`tab:third-results`) ← `phase15_tables.py` → `paper/sections/third-results.tex`, from `phase15/analysis.jsonl` | `phase15.py --part report` → `phase15/summary.md` §1 (laws outside the class, by setting and by law), §2 (the textbook laws, with the runs in which the form is recovered), §3 (the method against the sieve), §4 (the Wald test in place of the threshold), §5 (the laws); the table of the laws, Table S96 of the record supplement (`tab:third-laws`) ← `phase15_tables.py` → `paper/sections/third-laws.tex`, from `phase15/laws.json`. The table of the expectations in README §12.14 is assembled from §1 to §3; the shares 98 of 155 and "7 of 96" are counts of §1 | `phase15/analysis.jsonl` ← `--part analyse` | `phase15/arms.jsonl`, `runs.jsonl` ← `--part run`; `phase15/laws.json` ← `--part laws`; simulated samples |
| README §12.14, how the rule was chosen (the table of the earlier runs); the counts of the exploration quoted in the record supplement's Section S11.1 (`sec:third-check`, in `third.tex`), in README §11 and in the docstring of `phase15.py` | `phase15_exploration.py` → `phase15/exploration.md` (the rows "report alone" and "deviation <= 0.10" of its first table; the Wald test in the rows "Wald test, p >= 0.05" and in its second table) | `phase15/exploration.jsonl` ← the same run of the script | `phase12/arms.jsonl`, `phase14/arms.jsonl`; simulated samples |
| README §12.14, the check on the Engel curves of ENIGH 2022; the paragraph "The reduced-form check" of the record supplement's Section S20.5 (`sec:enigh-robust`, `paper/sections/supp-applications.tex`) | `phase15_enigh.py` → `phase15/enigh_check.md` (the table of the 24 cells and the two counts below it) | `phase15/enigh_check.json` ← the same run of the script | `phase12/apps_enigh.jsonl`; `data/enigh2022.csv` |
| README §12.15, the fourth evaluation: the primary outcome by cell and by law, the textbook laws, the first-stage F and the method against the sieve, the expectations; the record supplement's Section S11.4 (`sec:fourth`, in `paper/sections/third.tex`) and its Table S34 (`tab:fourth-results`) ← `phase16_tables.py` → `paper/sections/fourth-results.tex`, from `phase16/analysis.jsonl`; the sums over the third and the fourth evaluation in README §12.15 and in the record supplement's Section S11.5 (`sec:third-summary`) | `phase16.py --part report` → `phase16/summary.md` §1 (laws outside the class, by cell and by law), §2 (the textbook laws), §3 (the first-stage F and the method against the sieve). The table of the expectations in README §12.15 is assembled from §1 and §2. Not printed in the summary, and counted over the rows of `phase16/analysis.jsonl` (README §12.15 marks each): the three runs with a wrong amended verdict, with their errors and deviations; the form recovered in the 21 concordant textbook runs of `het8` and the 6 of the 7 kept there that are on the power law; the method closer than the sieve in 85 of the 96 textbook runs (also in that table); the amended verdict at the thresholds 0.05, 0.15 and 0.20. The sums with the third evaluation (154, 148, 297, 225, 72, 66, 77, 69) add the "All" and setting rows of §1 of `phase15/summary.md` and of `phase16/summary.md`; no script prints them | `phase16/analysis.jsonl` ← `--part analyse` | `phase16/arms.jsonl`, `runs.jsonl` ← `--part run`; `phase15/laws.json`; simulated samples |
| README §12.16, the fifth evaluation: the primary outcomes (P1 and P2), the tables by cell, by family and by law, the verdicts against the errors, the textbook laws, the whole-set verdict, the baselines, the candidate sets, the second search, the first-stage F, the expectations; the record supplement's Section S12 (`sec:fifth`, `paper/sections/fifth.tex`) and the record supplement's Section S13 (`sec:supp-fifth`, `paper/sections/supp-fifth.tex`), with their tables ← `phase17_tables.py` (§6.1) | `phase17.py --part report` → `phase17/summary.md` §1 (P1 and P2), §2 (verdicts against errors, all cells and by cell), §3 (by cell, by family, by law; the cost where the condition holds and where it fails), §4 (the whole accepted set), §5 (the textbook laws), §6 (the baselines: in the sample, on a fresh sample, the derivative), §7 (the candidate sets and the best candidate), §8 (the second search), §9 (the first-stage F). The table of the expectations in README §12.16 is assembled from §1, §3, §5, §6 and §8. Not printed in the summary, and counted over the rows of `phase17/analysis.jsonl` (README §12.16 marks each): the wrong amended verdicts by law (21 on `p17_bump_7`, 6 on `p17_bump_2`) and by cell, with the range of their errors; the laws for which every amended verdict is right (15) and for which none is (5); the three wrong amended verdicts on the kink law; the amended verdict at the thresholds 0.05, 0.15 and 0.20. The counts with "the baseline closer" (518, 114, 107, 635) are the complements of the summary's counts of the method closer, there being no ties | `phase17/analysis.jsonl` ← `--part analyse` | `phase17/arms.jsonl`, `runs.jsonl` ← `--part run`; `phase17/laws.json` ← `--part laws`; simulated samples |
| README §12.16, the size of the test behind the report; the record supplement's Section S12.5 (`sec:fifth-size`) and its Table S38 (`tab:fifth-size`) | `phase17_size.py --part report` → `phase17/size.md` (the table by design, the four laws pooled; the table by design and law) | `phase17/size.jsonl` ← `--part run` | simulated samples; no record |
| README §12.16, three tuning constants; the paragraph "Three tuning constants" of the record supplement's Section S12.5 (`sec:fifth-size`) and the record supplement's Section S13.3 (`sec:supp-fifth-sens`) with its Table S40 (`tab:fifth-sens`) | `phase17_sensitivity.py --part report` → `phase17/sensitivity.md` (one table, a row per variant). The ranges quoted in the text and the counts of runs more than 0.1 sd from the default (320 minus the last column) are read from that table | `phase17/sensitivity.jsonl` ← `--part run` | `phase17/runs.jsonl` (the saved fronts); simulated samples |
| README §12.16, the functionals of the Engel curve of food at home on ENIGH 2022; the record's Section 9.3 (`sec:apps-use`, `paper/sections/applications-main.tex`) and the record supplement's Section S20.4 (`sec:enigh-use`) with its Table S81 (`tab:enigh-use`) | `phase17_enigh.py --part report` → `phase17/enigh_use.md` ("Samples" with the comparison with the saved selection, "Selection, verdict and set", "Functionals" by sample, "Summary", "Timings") | `phase17/enigh_use.json` ← `--part search` and `--part analyse` | `data/enigh2022.csv`; `phase10/enigh.json`; `phase12/apps_enigh.jsonl` |
| README §12.17, the sixth evaluation: the final procedure against the templates alone, against one search and against the other candidate sets, the amended verdict, the fallback rule, the baselines, the units arm, the fifteen expectations; the record's Section 8.2 (`sec:sixth`, `paper/sections/evaluations-d1.tex`), the row of the sixth evaluation in its Table 11 (`tab:evaluations-d1`) and its Section 8.3; the record supplement's Section S15 (`sec:sixth-full`, `paper/sections/supp-sixth-full.tex`) with its Tables S46 and S47 (`tab:sixth-errors`, `tab:sixth-verdict`) and Section S16 (`sec:supp-sixth`, `paper/sections/supp-sixth.tex`) with its Tables S48 to S55; and the figures of the sixth evaluation in the record's abstract, introduction and Section 10 (§6.1) | `phase18.py --part report` → `phase18/summary.md` §1 (what each source of candidates adds: §1.1 errors of every estimator, §1.2 and §1.3 `p3` and `c1` against each competitor, §1.4 the other errors, §1.5 where the selected formula comes from, §1.6 by law), §2 (against one search), §3 (the verdict: §3.1 by class, cell and family, §3.2 by law, §3.3 against errors, §3.4 the guards side by side, §3.5 the whole accepted set), §4 (the hybrids), §5 (the baselines), §6 (units), §7 (Jacobian diagnostics and domain flags), §8 (failures and wall times), §9 (the laws and the first stage). The scoring of the expectations ← `phase18_expectations.py --part report` → `phase18/expectations.md` (one section per expectation, "Sensitivity to the stable version of the reduced-form check", "Things a reader should know", "Comparison with summary.md"). The outcomes by seed and the count of distinct draws ← `phase18_byseed.py` → `phase18/byseed.md`. No script writes the tables of the record: their rows are copied from these files by hand | `phase18/analysis.jsonl` ← `--part analyse`; `phase18/stable_check.jsonl` ← `phase18_expectations.py --part stable` | `phase18/arms.jsonl`, `runs.jsonl` ← `--part run`; `phase18/laws.json` ← `--part laws`; simulated samples; for `byseed.md`, also `arms.jsonl` of Phases 12 and 14 to 17 |
| README §12.18, the optimization audit; the sentence on it in the paragraph "Limitations" of the record's Section 10 (`sec:limits`); the record supplement's Section S1.8 (`sec:supp-tm-audit`) | `phase19_audit.py --part report` → `phase19/audit.md` §1 (reproduction of the saved values), §2 (counts by cell and by class of law), §3 (positive verdicts before and after), §4 (where the forms that enter the set were), §5 (time) | `phase19/audit.jsonl` ← `--part run` | `phase17/arms.jsonl`, `analysis.jsonl`; simulated samples |
| README §12.18, the conventional, the guarded and the calibrated statistic; the record supplement's Section S1.7 (`sec:supp-tm-stat`) with its Tables S1 and S2 (`tab:stat-size`, `tab:stat-power`) | `phase19_stat.py --part report` → `phase19/stat.md`, Part 1 (the set and the verdict on the 216 saved runs; not pre-specified) and Part 2 (size and power on new samples; specified before they were drawn). The rows of the two tables are copied from Part 2 by hand | `phase19/stat_sets.jsonl` ← `--part sets`; `phase19/stat_size.jsonl` ← `--part size` | `phase17/arms.jsonl`, `analysis.jsonl` for Part 1; simulated samples, seeds 1,900,000 and above, for Part 2 |
| README §12.18, the positive verdict at three levels; the record supplement's Section S1.9 (`sec:supp-tm-fullset`) with its Table S3 (`tab:fullset`) | `phase19_fullset.py --part report` → `phase19/fullset.md` §1 (the positive verdicts that survive each level), §2 (the optimized diameter against the sampled one of Phase 13), §3 (flags of the envelope) | `phase19/fullset.jsonl` ← `--part run` | `phase17/arms.jsonl`, `analysis.jsonl`; simulated samples |
| README §12.19, food at home on ENIGH 2022: five searches and the pooled set; the paragraph "Food at home" of the record's Section 9.2; in the record supplement, Table S93 (`tab:enigh-searches`), Figure S6 (`fig:enigh-forms`) and the paragraph "Five searches" of Section S20.5 (`sec:enigh-robust`) with its Table S83 (`tab:enigh-pooled-set`) | `phase20_stability.py --part report` → `phase20/stability.md` (the table of the five searches and the pooled set, "Agreement", "Timings"); the figure ← `phase20_figure.py --part figure` → `paper/figures/enigh_food_forms.pdf`, with what is drawn in `phase20/figure.md` | `phase20/stability.jsonl` ← `--part run`; `phase20/figure.json` | `phase20/stability_fronts.json` ← `--part search`; `phase20/weighted.jsonl`; `phase17/enigh_use.json`; `data/enigh2022.csv` |
| README §12.19, the uncertainty of the share and of the elasticity at median expenditure; the record's Section 9.3 (`sec:apps-use`); the record supplement's Table S94 (`tab:enigh-unc`) and Section S20.4 (`sec:enigh-use`) with its Table S82 (`tab:enigh-unc-cells`), and the ranges of the pooled set in Table S83 | `phase20_uncertainty.py --part report` → `phase20/uncertainty.md` ("Share at median expenditure", "Expenditure elasticity at median expenditure", "(c) by form", "The pooled five-search set: summaries (b) and (c)", "The sieve 2SLS by its number of splines", "(d) replications", "Timings") | `phase20/uncertainty.jsonl` ← `--part run` | `phase17/enigh_use.json`; `phase20/stability.jsonl` (the pooled set); `data/enigh2022.csv` |
| README §12.19, a bounded violation of the exclusion restriction; the first sentence of the paragraph "Checks" of the record's Section 9.2; the paragraph "A bounded violation of the exclusion restriction" of the record supplement's Section S20.5 with its Table S84 (`tab:enigh-excl`) | `phase20_exclusion.py --part report` → `phase20/exclusion.md` (the two directions, "The quadratic against the Working–Leser line", "At which \|γ\| each conclusion first changes") | `phase20/exclusion.jsonl` ← `--part run`; `phase20/exclusion_quad.jsonl` ← `--part quad` | `phase17/enigh_use.json` (the saved fronts); `data/enigh2022.csv` |
| README §12.19, the survey weights; the paragraph "Survey weights and the design" of the record supplement's Section S20.5 with its Table S85 (`tab:enigh-weighted`) | `phase20_weighted.py --part report` → `phase20/weighted.md` ("Selection, report and check", "Functionals of the selected formula and of the non-rejected forms", "Weighted search against unweighted search", "Timings") | `phase20/weighted.jsonl` ← `--part run` | `phase20/weighted_front.json` ← `--part search`; `phase17/enigh_use.json`; `data/enigh2022.csv` |
| README §12.19, the rank safeguard; the record supplement's Section S1.1 (`sec:supp-tm-criteria`) and the sentences on it in Section S20.9 (Angrist–Krueger) and in the record's Section 9.5 | `phase20_rank.py --part report` → `phase20/rank.md` (schooling; the demonstration of `phase5_discrete.py`; the 60 saved runs of design D4) | `phase20/rank.jsonl` ← `--part run` | `phase12/ak_method.json`; `phase4/analysis.jsonl`, `phase5/identification.jsonl`; `data/ak91.dta`; simulated samples |
| README §12.19, orange juice with covariances that allow dependence across weeks; the record supplement's Table S92 (`tab:oj-hac`) in its Section S20.8 (`sec:oj`) and the sentence on it in the record's Section 9.5 | `phase20_oj.py --part report` → `phase20/oj.md` ("Selection and report by covariance", "Per run", "Audit: J against S, and the rejections minimized again", "Domain of the selections under each covariance", "Cross-check: moving-block bootstrap of weeks", "Timings") | `phase20/oj.jsonl` ← `--part run`; `phase20/oj_audit.jsonl` ← `--part audit`; `phase20/domain.jsonl` | `phase11/oj.jsonl`, `phase12/apps_oj.jsonl`; `data/orangejuice_yx.csv` |
| README §12.19, the domain of the reported formulas; the record supplement's Section S20.6 (`sec:apps-domain`) with its Table S86 (`tab:domain`) | `phase20_domain.py --part report` → `phase20/domain.md` ("Counts", the violations on the central interval, on the sample range and on the wide interval, "Active kinks of max/min terms", "Quartiles within 0.01 of an active kink") | `phase20/domain.jsonl` ← `--part run` | `phase12/apps_*.jsonl`, `ak_method.json`; `phase17/enigh_use.json`; the records of Phase 20 named in §4.2; the data files |
| README §12.20, the re-analysis of the five evaluations; the last sentence of the record's Section 8.1 (`sec:earlier`); the record supplement's Section S14 (`sec:supp-reanalysis`, `paper/sections/supp-reanalysis.tex`) with its Tables S41 to S44 | `phase21_reanalysis.py --part report` → `phase21/summary.md` §1 (the positive verdict as a selective procedure: by class of law, by cell, by law), §2 (intervals that resample laws), §3 (the eleven templates alone as an estimator), §4 (hybrid rules on the records of Phase 17), §5 (the distance of the report and the accuracy measure), §7 (failures that the records show; the file has no §6), and `phase21/bylaw.md` §1 to §3 | `phase21/metrics.jsonl` ← `--part metrics`; `phase21/tplreport.jsonl` ← `--part tplreport` | `arms.jsonl` and `analysis.jsonl` of Phases 12 and 14 to 17; `phase15/exploration.jsonl`; simulated samples |
| README §12.20, the chronology of the five evaluations; the sentence on the evaluations as a sequence at the head of the record's Section 8 (`sec:evaluations-d1`); the record supplement's Section S14.6 (`sec:supp-re-chronology`) with its Table S45 (`tab:re-chronology`) | `phase21_chronology.py` → `phase21/chronology.md` §1 (dates and commits), §2 (what each evaluation fixed, changed and reused), §3 and §4 (the numbers of the abstract and of the introduction as they were when the file was written), §5 (those that are not a pre-specified outcome) | | the git history; the run logs `logs/phase*_run.log`, which are not in the repository |
| README §12.21, the reduced-form check recomputed with the stable version; the record supplement's Section S1.15 (`sec:supp-tm-check`) with its Table S6 (`tab:stable`), Section S14.5 (`sec:supp-re-stable`) and, for the sixth evaluation, Section S16.9 (`sec:supp-sixth-stable`) | `phase22_stable.py --part report` → `phase22_checks/stable.md` ("Summary", "Every amended verdict that changes", one section per group); for Phase 18, the section "Sensitivity to the stable version of the reduced-form check" of `phase18/expectations.md`; the examination of the defect ← `phase22_checks/defect_a_report.py` → printed (`phase22_checks/defect_a_report.txt`) | `phase22_checks/stable.jsonl` ← `--part run`; `phase22_checks/defect_a_rows_v2.jsonl` ← `defect_a_cf_deviation.py --part run`; `phase18/stable_check.jsonl` | the records of Phases 15, 16, 17, 20 and 21 named in §4.2; simulated samples; `data/enigh2022.csv` |
| README §12.22, the replication of the sixth evaluation with independent draws: the six expectations, the errors by class, cell and family, the paired comparisons, the verdict, the elasticity, the outcomes by seed index, failures and times; the second paragraph of the record's Section 8.2 (`sec:sixth-replication`) and the counts of the replication in its Section 8.3; the record supplement's Section S17 (`sec:supp-sixth-replication`, in `paper/sections/supp-sixth.tex`) with its Tables S56 to S60; and the figures of the replication in the record's introduction and Section 10 (§6.1) | `phase24.py --part report` → `phase24/summary.md` §1 (errors of every estimator, by class, cell and family), §2 (the final procedure against each other estimator: §2.1 in the sample, §2.2 on a fresh sample, §2.3 the derivative, §2.4 the central 80% of x, §2.5 the fallback rule), §3 (by law), §4 (the verdict as a selective prediction), §5 (the true form inside the class), §6 (the elasticity), §7 (by seed index), §8 (failures and wall times), §9 (the laws and the first stage). The scoring of the expectations ← `phase24.py --part expectations` → `phase24/expectations.md`; the same scoring on the records of the sixth evaluation ← `phase24.py --part known` (printed; the numbers are also in the docstring of `phase24.py`). The check of the draws ← `--part check` → `phase24/draws_check.md`. No script writes the tables of the record: their rows are copied from these files | `phase24/analysis.jsonl` ← `--part analyse` | `phase24/arms.jsonl`, `runs.jsonl` ← `--part run`; `phase18/laws.json`; simulated samples; for `--part known`, `phase18/analysis.jsonl` and `stable_check.jsonl` |
| README §12.23, the evaluation over the number of regressors and the sample size: the curves of the errors by d at n = 1,000 and by n for each d, by group of laws, P against each baseline, the verdict, the eight expectations; in the record, the design in Section 5.5 (`sec:lib-design`, `paper/sections/library.tex`) and the results in Sections 6.1 to 6.3 and 6.5 (`sec:curves`, `paper/sections/curves.tex`) with Tables 1 to 5 (Table 2, the arms on listed laws, is written by `phase36_arms_table.py`) and Figures 1 and 2; in the record supplement, Sections S5.1 and S5.2 (`sec:supp-curves`, `paper/sections/supp-curves.tex`) with Table S7 (the laws, `tab:lib-laws`), Tables S8 to S16 and Figures S1 and S2; and the figures of this evaluation in the record's abstract, introduction and Section 10 (§6.1 names the section of `phase26/summary.md` behind each) | `phase26.py --part report` → `phase26/summary.md`; the scoring of the expectations ← `phase26.py --part expectations` → `phase26/expectations.md`; the figures ← `--part figures` → `phase26/figures/curve_d_*.pdf`, `curve_n_*.pdf` (not committed: the repository ignores PDF files outside `paper/figures/`, where copies of them are, §5.8); the check of the draws ← `--part check` → `phase26/draws_check.md`; the tables ← `phase26_tables.py` → `paper/tables/curves_listed.tex`, `curves_offlist.tex`, `curves_verdict.tex` and the nine `supp_curves_{error,deriv,elast_rms}_{A,B,C}.tex`, from `phase26/analysis.jsonl`, and `curves_expectations.tex`, from the analysis records of this evaluation and of §12.24 | `phase26/analysis.jsonl` ← `--part analyse` | `phase26/runs.jsonl`, `phase26/search_cache/` ← `--part run`; `phase26/laws.json` ← `--part laws`; `phase18/laws.json`; simulated samples |
| README §12.24, the evaluation over instrument strength: the errors, the verdict and P against the baselines at four first-stage R² and at the cell of §12.23 at d = 2 and n = 1,000, the six expectations; in the record, the design in Section 5.6 (`sec:lib-strength`) and the results in Section 6.4 (`sec:curves-strength`) with Table 6 (`tab:curve-pi`), Figure 3 (`fig:curves-pi`) and the rows W1 to W6 of Table 5; in the record supplement, Section S5.3 (`sec:supp-curves-strength`), which has the design and the expectations in full (§6.1 names the section of `phase27/summary.md` behind each) | `phase27.py --part report` → `phase27/summary.md`; the scoring of the expectations ← `phase27.py --part expectations` → `phase27/expectations.md`; the figures ← `--part figures` → `phase27/figures/curve_pi_*.pdf` (not committed, as for Phase 26); the check of the draws ← `--part check` → `phase27/draws_check.md`; the table ← `phase26_tables.py` → `paper/tables/curve_pi.tex`, from `phase27/analysis.jsonl` and the rows of `phase26/analysis.jsonl` at d = 2, n = 1,000 and homoskedastic errors | `phase27/analysis.jsonl` ← `--part analyse` | `phase27/runs.jsonl`, `phase27/search_cache/` ← `--part run`; `phase26/laws.json`, `phase18/laws.json`; simulated samples |
| README §12.25, Engel curves with two regressors on ENIGH 2022 (per-capita expenditure endogenous, household size exogenous; eight budget shares): P's selection, verdict and set, the functionals at the median point and over the interior, the hold-out; in the record, Section 9.4 (`sec:apps-two`, `paper/sections/applications-main.tex`) with Table 13 (`tab:enigh2`) ← `phase28_tables.py` → `paper/tables/enigh2_main.tex`; in the record supplement, Section S20.7 (`sec:apps-two-supp`, `paper/sections/supp-applications.tex`) with Tables S87 to S91 (`tab:enigh2-P`, `tab:enigh2-food`, `tab:enigh2-elast`, `tab:enigh2-size` and `tab:enigh2-holdout`) ← `phase28_tables.py` → `paper/tables/supp_enigh2_P.tex`, `supp_enigh2_food.tex`, `supp_enigh2_elasticity.tex`, `supp_enigh2_d_logsize.tex`, `supp_enigh2_holdout.tex`, and Figure S7 (`fig:enigh2-food`) ← `phase28_figure.py` → `paper/figures/enigh2_food.pdf` | `phase28_enigh2.py --part report` → `phase28/summary.md` §0 (samples, K, first step, median point, interior), §1 (P on the whole sample: the selection, S and its critical value, the verdict, the forms not rejected with the distinct functions among them, the selections of the arms T, LT and ST, the constants at the bound, the AR intervals and the reasons of the report), §2 (functionals at the median point), §3 (functionals averaged over the interior points), §4 (hold-out by share), §5 (worker-seconds), §6 (failures); what the figure draws, with the spread of each curve at three points, ← `phase28_figure.py` → `phase28/figure.json` and `phase28/enigh2_food.png`. The tables are written from the records, not copied by hand; the figure was not fixed in advance (§8). Not printed in the summary: the S statistics of the eight templates (89.0 for the Working–Leser form with a shift in log h and 77.4 for the translog, for food at home; 52.5 to 1,416.6 over all shares), which are entries of `sets.P.checks` in the whole-sample rows of `phase28/runs.jsonl` (each candidate other than the selection, at its S minimizer, a template written with its starting constants), and the Wald standard error of the floor of food at home (0.015, `sets.P.se`) | `phase28/analysis.jsonl` ← `--part analyse` | `phase28/runs.jsonl`, `phase28/search_cache/` ← `--part run`; `data/enigh2022.csv` |
| README §12.26, the candidate records of the two evaluations and the exploration of selection rules (not specified in advance; not evidence); in the record, the paragraph of Section 7.1 (`sec:amend-rule`, `paper/sections/amendment.tex`) on how the rule was chosen, which reports none of its numbers | the tables of §12.26 for λ = 25 and 50 ← `phase29_rules.py` (standard output; no file); the tables of the rule as fixed, on the same samples, ← `phase30.py --part exploratory` → `phase30/exploratory.md`. Not printed by either: the counts by first-stage level in the samples of Phase 27 (positive in 5 and 11 of 108 samples at π = 0.15 and 0.25, within 0.2 in 0 and 7), which are `symiv.selection2` (`select2`, `select_original`, `verdict2`) applied to the lines of `phase29/candidates.jsonl.gz` with `phase` 27; the counts of the heteroskedastic cell of Phase 26 are the same functions applied to the lines with `phase` 26 and `cell` `het`, and `phase31.py --part exploratory` prints them in `phase31/exploratory.md` | `phase29/candidates.jsonl.gz` ← `phase29_candidates.py --part records`; `phase29/verify.jsonl` ← `--part verify` | `phase26/runs.jsonl`, `analysis.jsonl`, `laws.json`, `search_cache/`; `phase27/runs.jsonl`, `analysis.jsonl`, `search_cache/` |
| README §12.27, the test of the distance rule on new samples: the seven expectations, the verdict, the formula beside the spline where the verdict is positive, the selection, the reported estimate, what the test does not cover; in the record, Sections 7.1, 7.2 and 7.6 (`sec:amendment`, `paper/sections/amendment.tex`) with Table 7 (`tab:amend-expectations`) and Table 8 (`tab:amend-positive`), both set by hand; and the figures of this test in the record's abstract, introduction, Section 6.5 and Section 10 (§6.1) | `phase30.py --part analysis` → `phase30/expectations.md` (C1 to C7 with their parts and the counts by group) and `phase30/summary.md` ("Main cells, by group and d", "by group and n", "by d and n (all groups)", "Weak cells", "Where V2 is positive: the formula beside the spline", "Records"); the draws ← `phase30.py --part check` → `phase30/draws_check.md`. The heteroskedastic counts of the paragraph on the control-function condition are `symiv.selection2` applied to the 324 lines of `phase29/candidates.jsonl.gz` with `phase` 26 and `cell` `het` (22 of 108 positive in group A, all within 0.2, none in groups B and C; the new selection closer in 34 and farther in 63 samples of groups A and B; medians 0.162 against 0.121 and 0.520 against 0.312 in group B at d ≥ 2 and d = 1): `phase31/exploratory.md` (← `phase31.py --part exploratory`) prints them, except the median of group B pooled over d = 2 and 3, which no committed file prints | `phase30/candidates.jsonl` (with `phase30/runs.jsonl` and `analysis.jsonl`) ← `--part run` | `phase30/search_cache/`; `phase26/laws.json` |
| README §12.28, the test of the distance rule on new samples of the heteroskedastic cell: the five expectations, the verdict, the verdict of P on the same samples, the selection, what the rule gives up, what the test does not cover; in the record, Section 7.3 (`sec:amend-het`, `paper/sections/amendment.tex`) with Table 9 (`tab:amend-het`), set by hand, the paragraph on the control-function condition of Section 7.6, and the figures of this test in the record's abstract, introduction and Section 10 (§6.1) | `phase31.py --part analysis` → `phase31/expectations.md` (H1 to H5 with their counts by group and, for H5, by d) and `phase31/summary.md` ("By group and d", "Where V2 is positive: the formula beside the spline", "The verdict of P on the same samples, and the selections against the spline", "Records"); the draws ← `phase31.py --part check` → `phase31/draws_check.md`; the background on the used samples ← `phase31.py --part exploratory` → `phase31/exploratory.md` (not evidence) | `phase31/candidates.jsonl` (with `phase31/runs.jsonl` and `analysis.jsonl`) ← `--part run` | `phase31/search_cache/`; `phase26/laws.json`; for `exploratory`, `phase29/candidates.jsonl` |
| README §12.29, the distance rule on the Engel curves with two regressors, after the fact (post hoc; not specified in advance; not a test): the selection and the verdict of the rule for the eight shares on all households and on the halves, the functionals at the median household, the hold-out; in the record, the first four paragraphs of Section 7.5 (`sec:amend-app`, `paper/sections/amendment.tex`), which has no table, and the last sentence of Section 7.6 | `phase32_enigh2_distance.py --part report` → `phase32/summary.md` (§0 the checks, §1 and §2 all households, §3 the halves, §4 to §6 the functionals at the median household, §7 over the interior, §8 the hold-out) | `phase32/records.jsonl` ← `--part records` | `phase28/runs.jsonl`, `phase28/analysis.jsonl`; `data/enigh2022.csv` |
| README §12.30, the exploration of which estimate to report where the distance verdict is not positive (exploratory, on used samples; not specified in advance; not evidence): the diagnostics of the control-function condition, the 21 rules with the constants chosen on the samples of even seed index and the tables on the odd ones, the candidates Q1 to Q4 at fixed constants, the first step alone on 756 exploratory draws; in the record, the paragraph "How it was chosen" of Section 7.4 (`sec:amend-ext`, `paper/sections/amendment.tex`) | `phase33_explore.py --part rules` → `phase33/exploratory.md` ("Diagnostics of the control-function condition", "Summary: every rule tried", "Candidates for a pre-registered test, at fixed constants" with Q1, Q2, Q2', Q3 and Q4, "The first step alone under other failures of the control-function condition", "The rules, one by one") | `phase33/diag.jsonl` ← `--part diag`; `phase33/lm2.jsonl` ← `--part lm2`; `phase33/nonpar.jsonl` ← `--part nonpar` | `phase29/candidates.jsonl` (or `candidates.jsonl.gz`), `phase30/candidates.jsonl`, `phase31/candidates.jsonl`; `phase26/laws.json` |
| README §12.31, the test on new samples of the extended control function reported behind a test of the control-function condition: the thirteen expectations, the first step alone under five forms of the error, the reported estimate in the full samples, what the rule does not do, what the test does not cover; in the record, Section 7.4 (`sec:amend-ext`, `paper/sections/amendment.tex`) with Table 10 (`tab:amend-ext`), set by hand, the paragraph on the control-function condition of Section 7.6, the last row of the record supplement's Table S100, and the figures of this test in the record's abstract, introduction and Section 10 (§6.1) | `phase34.py --part analysis` → `phase34/expectations.md` (N1 to N6 and F1 to F7 with their parts and counts) and `phase34/summary.md` ("Part N: the first step alone", "Part F: the procedure P with its searches, the distance rule and R3", "Part F: Q4, recorded and not the rule under test", "Part F: the distance rule and the verdict of P on the same samples", "Records"); the draws ← `phase34.py --part check` → `phase34/draws_check.md`; the values that the thresholds were set against ← `phase34.py --part exploratory` → `phase34/exploratory.md` (not evidence) | `phase34/partN.jsonl` ← `--part runN`; `phase34/candidates.jsonl` (with `phase34/runs.jsonl` and `analysis.jsonl`) ← `--part run`; for `exploratory`, `phase34/exploratory_N.jsonl` | `phase34/search_cache/`; `phase26/laws.json`; for `exploratory`, the candidate records of Phases 29, 30 and 31 and `phase33/diag.jsonl`, `lm2.jsonl` |
| README §12.32, the extended first step on the Engel curves with two regressors, after the fact and in an adapted form (post hoc; not specified in advance; not a test): why the rule of §12.31 cannot be applied as it is, the adapted form, the calibration where the control-function condition holds with the reading rule, the toy design, the test and the reported estimate for the eight shares on all households and on the halves, the functionals at the median household, the hold-out; in the record, the paragraph "The extended first step on the same data" and the two paragraphs after it in Section 7.5 (`sec:amend-app`, `paper/sections/amendment.tex`), the sentences on the toy design in the paragraph "What it does not do" of Section 7.4, and the last sentence of the paragraph on the control-function condition of Section 7.6; no table | `phase35_enigh2_extcf.py --part report` → `phase35/summary.md` (§0 the checks, §1 the test and the reported estimate, §2 the distances of x2 from the spline and from the formulas and the two R², §3 and §4 the functionals at the median household, §5 over the interior, §6 the hold-out, §7 what is not comparable to the simulations); `--part null`, `--part toy` or `--part nullreport` → `phase35/null.md` (the reading rule, §1 the design as run, §2 and §3 the rejection rates of the two variants, §4 by share, §5 the distances from the truth, §6 the toy design, the limits of the calibration); `--part check` → `phase35/check.jsonl`, which no summary prints whole (the summary quotes it in its opening paragraph) | `phase35/records.jsonl` ← `--part records --adapted`; `phase35/null.jsonl` ← `--part null`; `phase35/toy.jsonl` ← `--part toy` | `phase28/runs.jsonl`; `phase32/records.jsonl`; `data/enigh2022.csv` |
| README §12.33, the explorations on used samples (exploratory; not specified in advance; not evidence): why the searches displace the true form on listed laws, the J test of the records, the base rates of the distance verdict, the rules that try the listed forms first, the distance rule on the one-regressor evaluations, the strength of the instruments in conventional units, and the intervals for an elasticity after the selection; in the record, the paragraph "The arms" of Section 6.1, the first paragraphs of Section 6.4, the J test in Section 7.1, "Base rates" in Section 7.2, "One regressor outside the class", "Listed forms first" and "Intervals after selection" in Section 7.6, and Section 10; in the record supplement, the last paragraph of Section S21 with Table S101 (`tab:supp-strength`) ← `phase36_strength_table.py` → `paper/tables/supp_strength.tex` | `phase36_listfirst.py --part tables` → `phase36/listfirst/exploratory.md` (Q1 the arms against the analysis records, Q2 why the pooled selection differs, "The J test of the records and its rejection rate at the true form", Q3 the rules, Q4 the base rates, Q5 how often the true form is selected, Q6 by law and the bootstrap, Q7 the one-regressor evaluations, "Every family, one by one"); `phase36_strength.py --part report` → `phase36/strength/strength.md` (§1 by level, d and n, §2 by phase and cell, §3 the application, §4 the levels at which the procedure worked and failed); `phase36_inference.py --part report` → `phase36/inference/results.md` (§1 listed laws, §2 by whether the form is the true one, §3 the true form without selection, §4 with the search formulas, §5 by law, §6 the other groups and weaker instruments, §7 without a split, §8 the J test and constants at the bound, §9 the value to which a wrong form converges, §10 the bootstrap of the spline, §11 the variance formula, §12 failures and time) | `phase36/listfirst/pairs.jsonl` ← `--part pairs`; `onereg.jsonl` ← `--part onereg`; `rules.jsonl` ← `--part tables`; `phase36/strength/samples.jsonl` ← `--part run`; `enigh.jsonl` ← `--part enigh`; `cells.jsonl` ← `--part report`; `phase36/inference/split.jsonl` ← `--part run`; `verify.jsonl`, `pseudo.jsonl`, `boot.jsonl`, `flags.jsonl` ← the parts of those names | the candidate records of Phases 29, 30, 31 and 34; the analysis records of Phases 26, 27, 30, 31 and 34; `phase33/diag.jsonl`, `lm2.jsonl`; `arms.jsonl` and `analysis.jsonl` of Phases 17, 18 and 24; `phase26/laws.json`; simulated samples; `data/enigh2022.csv` |
| README §12.33, the last part: the procedure built on the control function on used samples (exploratory; not evidence) and on the Engel curves with two regressors (post hoc); in the paper and its supplement, the sections, tables and figures listed for these records in §6.1 | `phase36_pcf.py --part report` → `phase36/pcf/exploratory.md`; `phase36_pcf_lf.py --part report` → `lf.md`; `phase36_pcf_lfg.py --part size` → the table kept as `lfg_size.txt`; `phase36_formula.py --part report` → `phase36/formula/exploratory.md`; `phase36_pcf_boot.py --part report` → `phase36/inference/boot_pcf.md`; `phase36_enigh_formula.py`, `phase36_enigh_boot.py`, `phase36_enigh_size.py --part report` → `phase36/enigh/summary.md`, `boot.md`, `size.md`; `phase36_enigh_distance.py` → `distance.md` (the distances centred and uncentred, the four starts, the profile) and `--part boot` → `constants_boot.md`; `phase36_enigh_check.py` → `check.md` (the check with P's J test, the richer splines, the moments alone, the hold-out, the elasticities of the sieve); `phase36_enigh_weights.py --boot 99` → `weights.md` (the averages unweighted and weighted, the difference of the two fits with its standard error, the reported formula). The numbers of the text are copied from these files by hand | `phase36/pcf/pcf.jsonl.gz`, `lf.jsonl`, `lfg.jsonl`, `verify.jsonl`; `phase36/formula/formula.jsonl`; `phase36/inference/boot_pcf.jsonl.gz`; `phase36/enigh/runs.jsonl`, `boot.jsonl`, `size.jsonl`, `distance.jsonl`, `constants_boot.jsonl`, `check.jsonl`, `weights.jsonl` | the candidate records of Phases 26, 27, 30, 31 and 34 (Part F) and their samples; `phase28/runs.jsonl` and its search fronts; `data/enigh2022.csv` |
| README §12.34, the evaluation of the procedure built on the control function: the design, the draws, the ten expectations, the function and the form, the searches against the lists, the weak cell, the intervals, the uncertainty over laws, the rivals, the failure of the condition, the post hoc analysis, the results by signal-to-noise (post hoc), the check at the size of the application and the development on the samples (development, post hoc); in the paper and its supplement, the sections, tables and figures listed for these records in §6.1 | `phase37.py --part check` → `phase37/draws_check.md`; `--part analysis` → `phase37/expectations.md` (E1 to E10) and `summary.md` (the formula and its verdict; the median function, derivative and elasticity errors; closer and farther against each rival; the uncertainty over laws; the coverage of the two intervals; the rejections; by law; the records); `phase37_posthoc.py` → `phase37/posthoc.md` (§1 each part of each expectation over laws; §2 recall; §3 losses; §4 the gap with the development samples; §5 the ranges of the regressors; §6 the design `hfs`; §7 the strong failure of the development samples); `phase37_checkn.py` → `phase37/cfdev/checkn.md` (the rejection rates of the check and of Hansen's J of the sieve by design, group and d); `phase37_snr.py` → `phase37/snr.md` (by third of the ratio, and by law); `phase37_cfdev.py --part report` → `phase37/cfdev/report.md` (§1 the median errors of every estimator; §2 closer and farther against the new baselines; §3 LM2 and the J test at the spline; §4 the candidate rules; §5 the intervals; §6 the relative errors of the elasticities), and `phase37_cfdev_tables.py`, which prints the numbers of the text on the development (among them the rates of the check at the sizes of the evaluation in the section `sec:supp-check`). The numbers of the text that are not in a table are copied from these files by hand | `phase37/runs.jsonl`, `analysis.jsonl`, `candidates.jsonl`, `formula.jsonl` ← `--part run`; `search_cache/`; `phase37/cfdev/checkn.jsonl` ← `phase37_checkn.py`; `phase37/cfdev/records.jsonl` ← `phase37_cfdev.py --part run`; `splinej.jsonl` ← `phase37_splinej.py` | `phase37/laws.json` (from `laws_d1.json` to `laws_d3.json` ← `phase37_laws.py`); simulated samples; for the gap of `posthoc.md`, `phase36/formula/formula.jsonl` and `phase26/laws.json`; for its section 7, `phase36/formula/formula.jsonl` and `analysis.jsonl` of Phases 26 and 34 |
| README §12.35, the second evaluation, of the procedure with a check of its condition: the design, the draws, the fourteen expectations, the sample without all its records, the results where the condition holds and where it fails, the split, the uncertainty over laws (computed after the results had been read); in the paper and its supplement, the sections, tables and figures listed for these records in §6.1 | `phase38.py --part check` → `phase38/draws_check.md`; `--part analysis` → `phase38/expectations.md` (E1 to E14) and `summary.md` (the verdicts; the median function and elasticity errors of every estimator; closer and farther than F, P and the spline; the split; the coverage of the intervals at the median point and at other points; the records); `phase38_tables.py`, which also computes the intervals over laws of `tab:second-lawci`. The numbers of the text that are not in a table are copied from these files by hand | `phase38/runs.jsonl`, `analysis.jsonl`, `candidates.jsonl`, `formula.jsonl`, `extras.jsonl`, `split.jsonl` ← `--part run`; `search_cache/` | `phase38/laws.json` (from `laws_d1.json` to `laws_d3.json` ← `phase38_laws.py`); simulated samples |
| README §12.36, the application to food Engel curves on three public samples, specified in advance: the samples, the units, the seven expectations, the food share on the three samples, the half samples, the textbook forms, the other shares and the groups by children; in the paper and its supplement, the sections, tables and figures listed for these records in §6.1 | `phase39.py --part analysis` → `phase39/expectations.md` (A1 to A7) and `summary.md` (the units, the elasticity at the median, the quartiles, the textbook forms, the splits); `phase39_tables.py`, which also prints the figures that the text quotes (`--facts`). The numbers of the text that are not in a table are copied from these by hand | `phase39/runs.jsonl`, `splits.jsonl` ← `--part run`; `search_cache/` | `data/candidates/engel95_bck2007/engel95.csv`, `engel_bdp1998/bdp-data.asc`, `engel_shiw_bn2015/bn-data.csv` (§2; not in the repository) |
| README §12.37, the comparison made after the two evaluations, on their samples (development, post hoc; not evidence): the averages of the forms that pass the tests, the richer basis of the lack-of-fit test, the rivals that use the control function, the listed candidates alone, the intervals that hold or repeat the tests, the pooled searches; in the paper, Section 8 (`sec:region`) with `tab:region-main` (the procedure on those samples) and, in the supplement, the section `sec:dev` with `tab:dev-main` and `tab:dev-cover` | `phase40_dev.py --part report` → `phase40/dev/report.md`; `phase40_tables.py` and `phase40_region_tables.py` (`--facts` prints the numbers that the text quotes) | `phase40/dev/records_37.jsonl`, `records_38.jsonl`, `pooled.jsonl` ← `--part run`, `--part pooled` | the records and search fronts of Phases 37 and 38; `phase37/seeds/` |
| README §12.38, the two tests and the check at fixed forms, specified in advance: the level at five true forms, the power against two departures, the pretest, the failure of the condition; in the paper, Section 4 (`sec:size`) with `tab:size-main`, and the sentences on it in Sections 1, 2 and 9; in the supplement, the section `sec:supp-size` with the tables `tab:size-*` | `phase40_size.py --part report` → `phase40/size/report.md`; `phase40_size_tables.py` (`--facts`) | `phase40/size/records.jsonl` ← `--part run` | simulated samples |
| README §12.39, the study calibrated to the three household samples and the application again, specified in advance: the coverage and length of the interval, the accuracy against the splines and the simple forms, the truths off the class, the tests and the check, the expectations; the application in four units and with a covariate, and the shape of the averages (not specified). In the paper, Sections 6 and 7.2 with Table 6; in the supplement, Sections S4 and S5 with Tables S44 to S52 | `phase41.py --part report` → `phase41/report.md`; `phase41_expect.py` → `expectations.md`; `phase41_tables.py` (`--facts`); `phase41_shape.py` → `shape.md` | `phase41/mc.jsonl` (committed as `mc.jsonl.gz`), `app.jsonl` ← `--part run`, `--part app`; `shape.jsonl` ← `phase41_shape.py` | the three data files of §2 |
| README §12.40, the study with two regressors calibrated to the household survey and the applications with more resamples, specified in advance: the accuracy against the polynomial with products, the splines, post-lasso and the textbook forms, the coverage and length of the intervals, the sample size, stronger endogeneity and a control function outside the control spline, what the searches add, the constants of the procedure, 399 resamples against 99, the expectations; the eight shares of the survey and the three Engel samples with 999 resamples. In the paper, Sections 5.1 and 7 with Tables 7 and 8; in the supplement, Sections S2 and S3 with Tables S31 to S43 and Figures S2 and S3 | `phase42.py --part report` → `phase42/report.md`; `phase42_expect.py` → `expectations.md`; `phase42_tables.py` → `facts.md` | `phase42/mc.jsonl`, `sens.jsonl`, `b399.jsonl` ← `--part run`; `app.jsonl` ← `--part app` and `phase42_shares.py` | `data/enigh2022.csv`, the three data files of §2 |
| README §12.41, the benchmark study with the searches in every replication, specified in advance: the accuracy against the polynomial with its degree by BIC, AIC and cross-validation, the post-lasso, the splines and the rules without the tests, what the searches add, the coverage and length of the intervals, the number of resamples, the size of the tests up to 32,000 households, samples drawn from the survey, the control spline, the applications with the test of the sieve's moments, the expectations. In the paper, Section 5 with Tables 2 to 5 and Figures 1 and 2; in the supplement, Section S1 with Tables S1 to S30 and Figure S1 | `phase44.py --part report` → `phase44/report.md`; `phase44_expect.py` → `expectations.md`; `phase44_tables.py` → `facts.md`; `phase44_main_tables.py` | `phase44/mc.jsonl` (committed as `mc.jsonl.gz`), `survey.jsonl`, `ctrl.jsonl`, `b399.jsonl`, `size.jsonl`, `app.jsonl` ← `--part run` | `data/enigh2022.csv`, the three data files of §2, `phase42/app.jsonl` |
| README §11, Phase 45, the application to the bias of the consumer price index, specified in advance | `phase45.py --part report` → `phase45/report.md`; `phase45_expect.py` → `expectations.md` | `phase45/app.jsonl` ← `--part run` | the five waves of the survey and `data/inpc_state_wave.csv` (§2) |
| README §11 and §12 headline sentences ("96–100% at n = 5000", "97% of the weak-instrument runs", "630 runs", …) | the same summaries | | |


### 6.1 The tables and figures of the four documents

The paper (`paper/main.tex`, 35 pages; its sections are the files `paper/sections/cf-*.tex` that `main.tex` inputs) has: Section 1 (`sec:cf-intro`): Introduction; Section 2 (`sec:cf`): The procedure; Section 3 (`sec:cf-cands`): The candidate formulas; Section 4 (`sec:size`, `cf-size.tex`): The two tests and the check at fixed forms; Section 5 (`sec:bench`, `cf-bench.tex`): The benchmark: a Monte Carlo study calibrated to a household survey, with the earlier study without the searches in Section 5.1 (`sec:multi`); Section 6 (`sec:calib`, `cf-calibrated.tex`): One regressor: a Monte Carlo study calibrated to three Engel samples; Section 7 (`sec:app`, `cf-engel.tex`): Applications, the budget shares of Mexican households in Section 7.1 (`sec:multi-app`), the bias of the price index read from the food Engel curve in Section 7.2 (`sec:cpi`) and food Engel curves on three samples in Section 7.3 (`sec:cf-engel`); Section 8 (`sec:region`, `cf-region.tex`): Where the search gains: two simulation studies with one to three regressors; Section 9 (`sec:cf-conclusion`): Conclusion. Its theorem is stated in Section 2.5 (`sec:cf-theory`, `cf-procedure.tex`); the assumptions and the other three results are in Section S15 of the supplement (`sec:supp-theory`).

Its supplement (`paper/supplement.tex`, 113 pages; the files `paper/sections/cf-supp-*.tex`) has: Section S1 (`sec:supp-bench`, `cf-supp-bench.tex`): The benchmark study: design, expectations and every table; Section S2 (`sec:supp-multi-text`, `cf-supp-multi-text.tex`): The earlier study with two regressors: its text; Section S3 (`sec:supp-multi`, `cf-supp-multi.tex`): The study with two regressors: expectations, other designs, searches and sensitivity; Section S4 (`sec:supp-engel-more`): The Engel samples: units, a covariate and shape; Section S5 (`sec:supp-calib`): The calibrated study and the application: expectations and further tables; Section S6 (`sec:supp-size`): The tests at fixed forms; Section S7 (`sec:full-design`, also `sec:new-results`): The two simulation studies of Section 8: design of the first; Section S8 (`sec:full-results`): The two simulation studies: results in full; Section S9 (`sec:supp-new-laws`): The first study: laws, draws, comparisons and results by law; Section S10 (`sec:supp-check`): The check of the condition on simulated samples; Section S11 (`sec:supp-second`): The second study: laws and further results; Section S12 (`sec:dev`): One formula or an average of the forms that pass; Section S13 (`sec:supp-engel-first`): Food Engel curves: the first-ranked formula on the three samples and on half samples; Section S14 (`sec:supp-app`): The Mexican household survey: data, instruments and survey weights; Section S15 (`sec:supp-cpi`, `cf-supp-cpi.tex`): The bias of the price index: design, limits and every table; Section S16 (`sec:supp-theory`): Assumptions and results for a fixed list of forms; Section S17 (`sec:supp-remarks`): Remarks on the assumptions and on candidates from the same sample; Section S18 (`app:cf-proofs`): Proofs for the procedure; Section S19 (`sec:supp-related`, `cf-supp-related.tex`): Related work in detail; Section S20 (`sec:supp-replication`): Replication: tables, figures, programs and records. "The first-formula rule" is the rule that reports the first-ranked formula alone, which the two simulation studies and the first run of the application specified; the paper proposes the average of the tested forms.

The numbers below are those of `paper/main.aux` and `paper/supplement.aux` after the build of 35 and 113 pages; the last table of the
supplement (`tab:replication`) gives the same map in the document itself. "The 971 samples" are those of `phase37/runs.jsonl`,
`analysis.jsonl`, `candidates.jsonl` and `formula.jsonl`, read through `phase37.load` (one sample of the 972 has no records; §5.4,
step 31); "the 791 samples" are those of Phase 38 that have all their records, read through `phase38.load` (§5.4, step 32). The
paths of the records are under `experiments/`.

**The paper**

| In the paper | Written by | From |
|---|---|---|
| Table 1 (`tab:size-main`: The two tests and the check at fixed forms: no search and no selection) | `phase40_size_tables.py` → `paper/tables/size_main.tex` | `phase40/size/records.jsonl` |
| Table 2 (`tab:p44-main-ratio`: The study specified in advance: the median function error of the procedure over that of a rival, with 95\% percentile intervals from 2,000 paired resamples) | `phase44_main_tables.py` → `paper/tables/p44_main_ratio.tex`, from `p44_ratio_s_poly.tex`, `p44_ratio_s_std.tex` and `p44_ratio_s_abl.tex` of `phase44_tables.py` | `phase44/mc.jsonl` |
| Table 3 (`tab:p44-main-search`: The study specified in advance: the procedure with the three symbolic-regression searches among its candidates against the procedure without them, on the same samples) | `phase44_main_tables.py` → `paper/tables/p44_main_search.tex`, from `p44_search.tex` | `phase44/mc.jsonl` |
| Table 4 (`tab:p44-main-cover`: The study specified in advance: coverage in percent of nominal 95\% intervals for the expenditure elasticity at the median household) | `phase44_main_tables.py` → `paper/tables/p44_main_cover.tex`, from `p44_cover_proc.tex` and `p44_cover_poly.tex` | `phase44/mc.jsonl` |
| Table 5 (`tab:p44-main-size`: The size of the tests at fixed forms in the calibrated design: rejection rates in percent at the 5\% level, with 95\% Wilson intervals) | `phase44_main_tables.py` → `paper/tables/p44_main_size.tex`, from `p44_size.tex` | `phase44/size.jsonl` |
| Table 6 (`tab:calib-cover`: The calibrated study: coverage and median length of 95\% intervals for the expenditure elasticity at the median household) | `phase41_tables.py` → `paper/tables/calib_cover.tex` | `phase41/mc.jsonl` (restored from `mc.jsonl.gz`, §5.4, step 35) |
| Table 7 (`tab:multi-app`: The Mexican survey (32,007 households in 9,003 sampling units): the expenditure elasticity of eight budget shares at the median household) | `phase42_tables.py` → `paper/tables/multi_app.tex` | `phase42/app.jsonl` |
| Table 8 (`tab:p45-main`: The bias of the consumer price index read from the drift of the food Engel curve, Mexico 2016 to 2024) | `phase45_tables.py` → `paper/tables/p45_main.tex` | `phase45/app.jsonl` |
| Table 9 (`tab:multi-app-engel`: The food share on the three Engel samples with 999 resamples: the expenditure elasticity at the median household) | `phase42_tables.py` → `paper/tables/multi_app_engel.tex` | `phase42/app.jsonl` |
| Table 10 (`tab:region-main`: The procedure on the samples of the two simulation studies with one to three regressors: median errors by group of laws) | `phase40_region_tables.py` → `paper/tables/region_main.tex` | `phase40/dev/records_37.jsonl`, `records_38.jsonl` |
| The numbers in the text on the benchmark study (the abstract, Sections 1, 2, 5, 7 and 9) | by hand, each checked against `phase44/facts.md`, written by `phase44_tables.py`, which compares its numbers with `phase44/report.md` and `expectations.md` | `phase44/mc.jsonl`, `survey.jsonl`, `ctrl.jsonl`, `b399.jsonl`, `size.jsonl`, `app.jsonl`; `phase44/expectations.md` |
| The numbers in the text on the earlier study with two regressors and on the applications to the survey and to the Engel samples with 999 resamples (Sections 5.1 and 7, and Section S2 of the supplement) | by hand, each checked against `phase42/facts.md`, written by `phase42_tables.py` | `phase42/mc.jsonl`, `sens.jsonl`, `b399.jsonl`, `app.jsonl`; `phase42/expectations.md` |
| The numbers in the text on the calibrated study with one regressor (the abstract, Sections 1, 2, 6 and 9) | by hand, each checked against `phase41_tables.py --facts` | `phase41/mc.jsonl`; `phase41/expectations.md` |
| The numbers in the text on the application to the three Engel samples (Sections 1, 7.2 and 9, and Section S2 of the supplement) | by hand, each checked against `phase41_tables.py --facts` | `phase41/app.jsonl`; for the paragraph on shape, `phase41/shape.md` and `shape.jsonl`, written by `phase41_shape.py` (not part of the specification) |
| The numbers in the text on the two simulation studies with one to three regressors (Sections 1, 2, 8 and 9) | by hand, each checked against `phase40_region_tables.py --facts` | `phase40/dev/records_37.jsonl`, `records_38.jsonl`; `phase40/dev/report.md` |
| The numbers in the text on the tests at fixed forms (the abstract, Sections 1, 2, 4 and 9) | by hand, each checked against `phase40_size_tables.py --facts` | `phase40/size/records.jsonl` |
| The calibration figures of Sections 2.4 and 6 (first-stage R², ratios of signal to noise) | by hand | `phase41/trial/calibration.md`, written by `phase41.py --part calib` |
| Figure 1 (`fig:p44-ratio`: Ratio of the median function error of the procedure to that of the polynomial in the two logs with products, by truth, 2,000 households) | `phase44_tables.py` → `paper/figures/p44_ratio.pdf` (and `phase44/p44_ratio.png`) | `phase44/mc.jsonl` |
| Figure 2 (`fig:p44-cover`: Coverage of nominal 95\% intervals for the expenditure elasticity at the median household, by truth, 2,000 households) | `phase44_tables.py` → `paper/figures/p44_cover.pdf` (and `phase44/p44_cover.png`) | `phase44/mc.jsonl` |

**Its supplement**

| In the supplement | Written by | From |
|---|---|---|
| Table S1 (`tab:p44-truths`: The truths of the study) | `phase44_tables.py` → `paper/tables/p44_truths.tex` | `phase44/calibration.json`; the survey (`data/enigh2022.csv`) |
| Table S2 (`tab:p44-expect`: The expectations fixed with the specification of the study, before any replication of its design, and what was found: 10 of 13 were met) | `phase44_tables.py` → `paper/tables/p44_expect.tex` | `phase44/expectations.md` ← `phase44_expect.py`; the records of the six blocks |
| Table S3 (`tab:p44-accuracy`: The study with the searches in every replication: median function error, RMS(f̂ − f0)/sd(f0), over the replications of each truth (200 at n = 2,000, 120 at n = 8,000)) | `phase44_tables.py` → `paper/tables/p44_accuracy.tex` | `phase44/mc.jsonl` |
| Table S4 (`tab:p44-accuracy-b`: The study with the searches in every replication: median function error, RMS(f̂ − f0)/sd(f0), over the replications of each truth (200 at n = 2,000, 120 at n = 8,000)) | `phase44_tables.py` → `paper/tables/p44_accuracy.tex` | `phase44/mc.jsonl` |
| Table S5 (`tab:p44-ratio-s-poly`: The same study: the median function error of the procedure with the searches among its candidates over that of the polynomial rivals in the two logs with products, with 95\% percentile intervals from 2,000 resamples of the replications of a cell, the same replications for the two estimators) | `phase44_tables.py` → `paper/tables/p44_ratio_s_poly.tex` | `phase44/mc.jsonl` |
| Table S6 (`tab:p44-ratio-s-std`: The same study: the median function error of the procedure with the searches among its candidates over that of the other rivals, with 95\% percentile intervals from 2,000 resamples of the replications of a cell, the same replications for the two estimators) | `phase44_tables.py` → `paper/tables/p44_ratio_s_std.tex` | `phase44/mc.jsonl` |
| Table S7 (`tab:p44-ratio-s-abl`: The same study: the median function error of the procedure with the searches among its candidates over that of the simpler rules built from the same candidates and tests, with 95\% percentile intervals from 2,000 resamples of the replications of a cell, the same replications for the two estimators) | `phase44_tables.py` → `paper/tables/p44_ratio_s_abl.tex` | `phase44/mc.jsonl` |
| Table S8 (`tab:p44-ratio-ns-poly`: The same study: the median function error of the procedure without the searches over that of the polynomial rivals in the two logs with products, with 95\% percentile intervals from 2,000 resamples of the replications of a cell, the same replications for the two estimators) | `phase44_tables.py` → `paper/tables/p44_ratio_ns_poly.tex` | `phase44/mc.jsonl` |
| Table S9 (`tab:p44-ratio-ns-std`: The same study: the median function error of the procedure without the searches over that of the other rivals, with 95\% percentile intervals from 2,000 resamples of the replications of a cell, the same replications for the two estimators) | `phase44_tables.py` → `paper/tables/p44_ratio_ns_std.tex` | `phase44/mc.jsonl` |
| Table S10 (`tab:p44-ratio-ns-abl`: The same study: the median function error of the procedure without the searches over that of the simpler rules built from the same candidates and tests, with 95\% percentile intervals from 2,000 resamples of the replications of a cell, the same replications for the two estimators) | `phase44_tables.py` → `paper/tables/p44_ratio_ns_abl.tex` | `phase44/mc.jsonl` |
| Table S11 (`tab:p44-risk-mean`: The same study: the mean over the replications of the function error, for the procedure with and without the searches, the polynomial with its degree by BIC and by AIC, the polynomial average with BIC weights, the post-lasso, the spline of the first step, the BIC choice among the templates and the BIC average of the five first forms without tests (candidates with the searches)) | `phase44_tables.py` → `paper/tables/p44_risk.tex` | `phase44/mc.jsonl` |
| Table S12 (`tab:p44-risk-rms`: The same study: the root mean square over the replications of the function error, for the procedure with and without the searches, the polynomial with its degree by BIC and by AIC, the polynomial average with BIC weights, the post-lasso, the spline of the first step, the BIC choice among the templates and the BIC average of the five first forms without tests (candidates with the searches)) | `phase44_tables.py` → `paper/tables/p44_risk.tex` | `phase44/mc.jsonl` |
| Table S13 (`tab:p44-risk-p90`: The same study: the 90th percentile over the replications of the function error, for the procedure with and without the searches, the polynomial with its degree by BIC and by AIC, the polynomial average with BIC weights, the post-lasso, the spline of the first step, the BIC choice among the templates and the BIC average of the five first forms without tests (candidates with the searches)) | `phase44_tables.py` → `paper/tables/p44_risk.tex` | `phase44/mc.jsonl` |
| Table S14 (`tab:p44-cover-proc`: The same study: coverage in percent of the nominal 95\% intervals for the expenditure elasticity at the median household (Monte Carlo standard error in parentheses) and their median length: the intervals of the procedure and of the two rules without tests) | `phase44_tables.py` → `paper/tables/p44_cover_proc.tex` | `phase44/mc.jsonl` |
| Table S15 (`tab:p44-cover-poly`: The same study: coverage in percent of the nominal 95\% intervals for the expenditure elasticity at the median household (Monte Carlo standard error in parentheses) and their median length: the intervals of the polynomial rivals, of the BIC choice among the templates and of the post-lasso; every choice (degree, weights, template, terms) is repeated in every resample) | `phase44_tables.py` → `paper/tables/p44_cover_poly.tex` | `phase44/mc.jsonl` |
| Table S16 (`tab:p44-cover-more`: The same study: coverage in percent of the nominal 95\% intervals for the expenditure elasticity at the median household (Monte Carlo standard error in parentheses) and their median length: the intervals of the pretest rivals (the tests repeated in every resample), of the spline of the first step with its tuning held and chosen again, of the richer spline, of the fixed translog and of 2SLS (delta method)) | `phase44_tables.py` → `paper/tables/p44_cover_more.tex` | `phase44/mc.jsonl` |
| Table S17 (`tab:p44-points-quart`: The same study: coverage in percent of the nominal 95\% intervals for the expenditure elasticity at the lower and at the upper quartile of expenditure per head (household size at its median)) | `phase44_tables.py` → `paper/tables/p44_points.tex` | `phase44/mc.jsonl` |
| Table S18 (`tab:p44-points-mean`: The same study: coverage in percent of the nominal 95\% intervals for the expenditure elasticity at the median household and for its mean over 50 interior households) | `phase44_tables.py` → `paper/tables/p44_points.tex` | `phase44/mc.jsonl` |
| Table S19 (`tab:p44-points-sizes`: The same study: coverage in percent of the nominal 95\% intervals for the expenditure elasticity at the median expenditure and the two other household sizes) | `phase44_tables.py` → `paper/tables/p44_points.tex` | `phase44/mc.jsonl` |
| Table S20 (`tab:p44-points-sizeeff`: The same study: coverage in percent of the nominal 95\% intervals for the effect of household size on the share, ∂w/∂log x2, at the median household and on average over the interior households) | `phase44_tables.py` → `paper/tables/p44_points.tex` | `phase44/mc.jsonl` |
| Table S21 (`tab:p44-b399`: The number of resamples: the intervals from 399 resamples and from the first 99 and 199 of them, on the same samples (n = 2,000, without the searches)) | `phase44_tables.py` → `paper/tables/p44_b399.tex` | `phase44/b399.jsonl` |
| Table S22 (`tab:p44-search`: The same study: the procedure with the three symbolic-regression searches among its candidates against the procedure without them, on the same samples (the searches are deterministic given their seeds)) | `phase44_tables.py` → `paper/tables/p44_search.tex` | `phase44/mc.jsonl` |
| Table S23 (`tab:p44-tests`: The same study, the tests inside the procedure, in percent of the replications of a cell at the 5\% level) | `phase44_tables.py` → `paper/tables/p44_tests.tex` | `phase44/mc.jsonl` |
| Table S24 (`tab:p44-degree`: The same study: the degree of the polynomial in the two logs with all products that BIC, AIC and five-fold cross-validation choose, in percent of the replications of a cell; the mean weights of the three degrees in the averages with BIC weights and with Mallows weights; the median number of terms that the post-lasso keeps) | `phase44_tables.py` → `paper/tables/p44_degree.tex` | `phase44/mc.jsonl` |
| Table S25 (`tab:p44-size`: The size of the tests at fixed forms: rejection rates at the 5\% level, in percent, with 95\% Wilson intervals, of the additive form and of the translog fitted with the control columns, in samples of the additive truth (both forms are true) and of the translog truth (the translog is true; the additive form is false, so that its rows are power)) | `phase44_tables.py` → `paper/tables/p44_size.tex` | `phase44/size.jsonl` |
| Table S26 (`tab:p44-survey`: Samples of the survey as they are: households drawn without replacement with their observed share, or whole sampling units (estimators and resamples clustered), so that whatever failure of the control-function condition the survey holds is in the sample) | `phase44_tables.py` → `paper/tables/p44_survey.tex` | `phase44/survey.jsonl` |
| Table S27 (`tab:p44-ctrl`: When the control function is a sine of the first-stage residual with three times the standard deviation of the control function of the survey (n = 2,000, without the searches, no intervals): the whole procedure and the rivals with 3, 4, 6 and 8 columns in the control spline, and with the number that five-fold cross-validation of the first step chooses) | `phase44_tables.py` → `paper/tables/p44_ctrl.tex` | `phase44/ctrl.jsonl` |
| Table S28 (`tab:p44-cfz`: When the confounding is not additive: the control function of the survey times three and times (1 + z), z the standardised first-stage fitted value, so that no function of the first-stage residual alone removes it (n = 2,000, without the searches), beside the cell with the design of the survey) | `phase44_tables.py` → `paper/tables/p44_ctrl.tex` | `phase44/mc.jsonl` |
| Table S29 (`tab:p44-app-tests`: The applications, the moment conditions alone: beside the check of the control-function condition, the overidentification test of the instrument moments without that condition (Hansen's J for a sieve 2SLS, robust, clustered by sampling unit where the sample has them), for the additive form and the translog in logs, for the sieve that the moments-only estimator chooses, and for every spline sieve of its grid with fewer columns than moments) | `phase44_tables.py` → `paper/tables/p44_app.tex` | `phase44/app.jsonl` |
| Table S30 (`tab:p44-app-est`: The applications: the expenditure elasticity at the median household) | `phase44_tables.py` → `paper/tables/p44_app.tex` | `phase44/app.jsonl`; `phase42/app.jsonl` for the procedure's estimate and interval |
| Table S31 (`tab:multi-accuracy`: The study calibrated to the Mexican survey, two regressors, n = 2,000: median function error by truth, and how often the procedure is closer than the polynomial with products) | `phase42_tables.py` → `paper/tables/multi_accuracy.tex` | `phase42/mc.jsonl` |
| Table S32 (`tab:multi-coverage`: The same study, n = 2,000: coverage and median length of the 95\% intervals for the expenditure elasticity at the median household, and coverage for the effect of household size) | `phase42_tables.py` → `paper/tables/multi_coverage.tex` | `phase42/mc.jsonl` |
| Table S33 (`tab:multi-n`: The same study by sample size: median function errors, how often an average is reported, coverage of the interval) | `phase42_tables.py` → `paper/tables/multi_n.tex` | `phase42/mc.jsonl` |
| Table S34 (`tab:multi-expect`: The expectations fixed with the specification of the study with two regressors, before any replication of its design, and what was found) | `phase42_tables.py` → `paper/tables/multi_expect.tex`, which reads met and not met from `phase42/expectations.md` and computes the figures again | `phase42/expectations.md` ← `phase42_expect.py`; `phase42/mc.jsonl`, `sens.jsonl`, `b399.jsonl`, `app.jsonl` |
| Table S35 (`tab:multi-variants`: The same study, n = 2,000, when the endogeneity is stronger and when the control function is outside the control spline) | `phase42_tables.py` → `paper/tables/multi_variants.tex` | `phase42/mc.jsonl` |
| Table S36 (`tab:multi-search`: The same study: the procedure with the three searches among its candidates against the procedure without them, on the same replications) | `phase42_tables.py` → `paper/tables/multi_search.tex` | `phase42/mc.jsonl` |
| Table S37 (`tab:multi-sens`: The same study, sensitivity to the constants of the procedure) | `phase42_tables.py` → `paper/tables/multi_sens.tex` | `phase42/sens.jsonl` |
| Table S38 (`tab:multi-b399`: The same study: the interval of the procedure with 99 and with 399 resamples on the same samples) | `phase42_tables.py` → `paper/tables/multi_sens.tex` | `phase42/b399.jsonl` |
| Table S39 (`tab:multi-ratios`: The same study: the median function error of the procedure (without the searches) over that of the polynomial with products, the spline of the first step, the post-lasso, the choice by BIC among the textbook templates and the fixed translog, with 95\% percentile intervals from 2,000 resamples of the replications of a cell, the same replications for the two estimators) | `phase42_tables.py` → `paper/tables/multi_ratios.tex` | `phase42/mc.jsonl` (written after the first tables; not part of the specification) |
| Table S40 (`tab:multi-points`: The same study, n = 2,000, without the searches: coverage in percent of the nominal 95\% intervals for the expenditure elasticity at the lower quartile, the median and the upper quartile of expenditure per head (household size at its median) and for the mean elasticity over 50 interior households; 200 replications of each truth, so that the standard error of an entry is 1.5 points at 95\% and 3.5 at 50\%) | `phase42_tables.py` → `paper/tables/multi_points.tex` | `phase42/mc.jsonl` (written after the first tables; not part of the specification) |
| Table S41 (`tab:multi-degree`: The same study: the degree that BIC chooses, in percent of the replications of a cell, for the polynomial in the two logs with all products (total degree one to three) and for the polynomial without products, and the median number of terms that the post-lasso keeps) | `phase42_tables.py` → `paper/tables/multi_degree.tex` | `phase42/mc.jsonl` (written after the first tables; not part of the specification) |
| Table S42 (`tab:multi-risk`: The same study: the mean, the root mean square and the 90th percentile over the replications of the function error, for the procedure (without the searches), the polynomial with products, the post-lasso and the spline of the first step) | `phase42_tables.py` → `paper/tables/multi_risk.tex` | `phase42/mc.jsonl` (written after the first tables; not part of the specification) |
| Table S43 (`tab:multi-tests`: The same study, the tests inside the procedure (without the searches), in percent of the replications of a cell at the 5\% level) | `phase42_tables.py` → `paper/tables/multi_tests.tex` | `phase42/mc.jsonl` (written after the first tables; not part of the specification) |
| Table S44 (`tab:engel2-main`: The food share on the three samples: the procedure beside the Working--Leser form, the quadratic in logs and the splines) | `phase41_tables.py` → `paper/tables/engel2_main.tex` | `phase41/app.jsonl` |
| Table S45 (`tab:engel2-units`: The food share on the three samples: the tested average with expenditure in four units, and with a covariate) | `phase41_tables.py` → `paper/tables/engel2_units.tex` | `phase41/app.jsonl`; the columns of shape from `phase41/shape.jsonl`, written by `phase41_shape.py` |
| Table S46 (`tab:calib-expectations`: The expectations of the calibrated study as they were committed before the run, with their outcomes) | by hand, in `paper/sections/cf-supp-calibrated.tex`, each outcome checked against `phase41/expectations.md` and `phase41_tables.py --facts` | `phase41/expectations.md`, written by `phase41_expect.py` from `phase41/mc.jsonl` and `app.jsonl` |
| Table S47 (`tab:engel2-expectations`: The expectations of the application as they were committed before the run, with their outcomes) | by hand, in `paper/sections/cf-supp-calibrated.tex`, checked in the same way | `phase41/expectations.md` |
| Table S48 (`tab:calib-elast`: The calibrated study: median elasticity error) | `phase41_tables.py` → `paper/tables/calib_elast.tex` | `phase41/mc.jsonl` (restored from `mc.jsonl.gz`, §5.4, step 35) |
| Table S49 (`tab:calib-tests`: The calibrated study, by cell: how often an average is reported, the first step, and the rejection rates of the two tests and the check) | `phase41_tables.py` → `paper/tables/calib_tests.tex` | `phase41/mc.jsonl` (restored from `mc.jsonl.gz`, §5.4, step 35) |
| Table S50 (`tab:calib-intervals`: The calibrated study: coverage of eleven intervals by truth, and their relative length) | `phase41_tables.py` → `paper/tables/calib_intervals.tex` | `phase41/mc.jsonl` (restored from `mc.jsonl.gz`, §5.4, step 35) |
| Table S51 (`tab:calib-variants`: The calibrated study, the cells with a covariate and with the heteroskedasticity of the first stage kept) | `phase41_tables.py` → `paper/tables/calib_variants.tex` | `phase41/mc.jsonl` (restored from `mc.jsonl.gz`, §5.4, step 35) |
| Table S52 (`tab:calib-error`: The study calibrated to the three household samples: median function error over 400 replications of each cell) | `phase41_tables.py` → `paper/tables/calib_error.tex` | `phase41/mc.jsonl` (restored from `mc.jsonl.gz`, §5.4, step 35) |
| Table S53 (`tab:size-wl`: The tests at the true form a + bx: rejection rates at the 5\% level in percent, with Monte Carlo standard erro) | `phase40_size_tables.py` → `paper/tables/size_forms.tex` | `phase40/size/records.jsonl` |
| Table S54 (`tab:size-power`: The tests at the true form a x^: rejection rates at the 5\% level in percent, with Monte Carlo standard errors) | `phase40_size_tables.py` → `paper/tables/size_forms.tex` | `phase40/size/records.jsonl` |
| Table S55 (`tab:size-hyper`: The tests at the true form a/(b + x): rejection rates at the 5\% level in percent, with Monte Carlo standard e) | `phase40_size_tables.py` → `paper/tables/size_forms.tex` | `phase40/size/records.jsonl` |
| Table S56 (`tab:size-kink`: The tests at the true form a x + b(x - c, 0): rejection rates at the 5\% level in percent, with Monte Carlo st) | `phase40_size_tables.py` → `paper/tables/size_forms.tex` | `phase40/size/records.jsonl` |
| Table S57 (`tab:size-cd`: The tests at the true form A x_1^ x_2^: rejection rates at the 5\% level in percent, with Monte Carlo standard) | `phase40_size_tables.py` → `paper/tables/size_forms.tex` | `phase40/size/records.jsonl` |
| Table S58 (`tab:size-quad-50`: Power at a fixed wrong form, first-stage R^2 of 0) | `phase40_size_tables.py` → `paper/tables/size_power.tex` | `phase40/size/records.jsonl` |
| Table S59 (`tab:size-quad-18`: Power at a fixed wrong form, first-stage R^2 of 0) | `phase40_size_tables.py` → `paper/tables/size_power.tex` | `phase40/size/records.jsonl` |
| Table S60 (`tab:size-quad-04`: Power at a fixed wrong form, first-stage R^2 of 0) | `phase40_size_tables.py` → `paper/tables/size_power.tex` | `phase40/size/records.jsonl` |
| Table S61 (`tab:size-mix-50`: Power at a fixed wrong form, first-stage R^2 of 0) | `phase40_size_tables.py` → `paper/tables/size_power.tex` | `phase40/size/records.jsonl` |
| Table S62 (`tab:size-mix-18`: Power at a fixed wrong form, first-stage R^2 of 0) | `phase40_size_tables.py` → `paper/tables/size_power.tex` | `phase40/size/records.jsonl` |
| Table S63 (`tab:size-fail`: The true form is fitted and the control-function condition fails, first-stage R^2 of 0) | `phase40_size_tables.py` → `paper/tables/size_fail.tex` | `phase40/size/records.jsonl` |
| Table S64 (`tab:new-expectations`: The ten expectations fixed before the samples were drawn) | `phase37_tables_971.py` → `paper/tables/new_expectations.tex` | the 971 samples of `phase37/` |
| Table S65 (`tab:new-main`: The procedure on new laws) | `phase37_tables_971.py` → `paper/tables/new_main.tex` | the 971 samples of `phase37/` |
| Table S66 (`tab:new-rivals`: Median errors by group of laws and number of regressors, over the five designs in which the control-function c) | `phase37_tables_971.py` → `paper/tables/new_rivals.tex` | the 971 samples of `phase37/` |
| Table S67 (`tab:new-coverage`: Inference on new laws) | `phase37_tables_971.py` → `paper/tables/new_coverage.tex` | the 971 samples of `phase37/` |
| Table S68 (`tab:second-expectations`: The fourteen expectations of the second evaluation, fixed before its samples were drawn) | `phase38_tables.py` → `paper/tables/second_expectations.tex` | the 791 samples of `phase38/` |
| Table S69 (`tab:second-main`: The second evaluation: median errors by group of laws and design, n = 1,000) | `phase38_tables.py` → `paper/tables/second_main.tex` | the 791 samples of `phase38/` |
| Table S70 (`tab:second-verdicts`: The second evaluation: what is reported) | `phase38_tables.py` → `paper/tables/second_verdicts.tex` | the 791 samples of `phase38/` |
| Table S71 (`tab:second-coverage`: The second evaluation: coverage of nominal 95\% intervals for the law's elasticity, one interval per regressor) | `phase38_tables.py` → `paper/tables/second_coverage.tex` | the 791 samples of `phase38/` |
| Table S72 (`tab:new-laws`: The 54 laws of the evaluation, as code) | `phase37_tables.py` → `paper/tables/supp_new_laws.tex` | `phase37/laws*.json`, `draws_check.md` |
| Table S73 (`tab:new-draws`: The draws of the generator of the laws, by outcome) | `phase37_tables.py` → `paper/tables/supp_new_laws.tex` | `phase37/laws*.json`, `draws_check.md` |
| Table S74 (`tab:new-bylaw`: The procedure by law) | `phase37_tables_971.py` → `paper/tables/supp_new_bylaw.tex` | the 971 samples of `phase37/` |
| Table S75 (`tab:new-snr`: Results by the ratio of signal to noise of the law, in the five designs in which the control-function conditio) | `phase37_snr.py` → `paper/tables/supp_snr.tex` | the 971 samples |
| Table S76 (`tab:seeds`: The procedure with its searches run three times on the same sample: 54 samples of the first evaluation, one pe) | `phase37_seeds.py`; set by hand in `paper/sections/cf-supp-evaluation.tex` | `phase37/seeds/report.md` |
| Table S77 (`tab:second-laws`: The 72 laws of the second evaluation, as code: the 24 with one regressor (Tables~tab:second-laws-2 and~tab:sec) | `phase38_tables.py` → `paper/tables/supp_second_laws.tex` | the 791 samples of `phase38/` |
| Table S78 (`tab:second-laws-2`: The laws of the second evaluation with two regressors) | `phase38_tables.py` → `paper/tables/supp_second_laws.tex` | the 791 samples of `phase38/` |
| Table S79 (`tab:second-laws-3`: The laws of the second evaluation with three regressors) | `phase38_tables.py` → `paper/tables/supp_second_laws.tex` | the 791 samples of `phase38/` |
| Table S80 (`tab:second-rivals`: The second evaluation: median errors of every estimator by group of laws, over the designs in which the contro) | `phase38_tables.py` → `paper/tables/supp_second_rivals.tex` | the 791 samples of `phase38/` |
| Table S81 (`tab:second-byd`: The second evaluation by number of regressors, over the designs in which the control-function condition holds) | `phase38_tables.py` → `paper/tables/supp_second_byd.tex` | the 791 samples of `phase38/` |
| Table S82 (`tab:second-split`: The split version of the procedure in the second evaluation) | `phase38_tables.py` → `paper/tables/supp_second_split.tex` | the 791 samples of `phase38/` |
| Table S83 (`tab:second-points`: The second evaluation: coverage of the bootstrap of the reported formula at other points) | `phase38_tables.py` → `paper/tables/supp_second_points.tex` | the 791 samples of `phase38/` |
| Table S84 (`tab:second-lawci`: The second evaluation: the main figures of the expectations with 95\% intervals over laws) | `phase38_tables.py` → `paper/tables/supp_second_lawci.tex` | the 791 samples of `phase38/` |
| Table S85 (`tab:dev-main`: What should be reported: a comparison computed after the results of both simulation studies were known, on the) | `phase40_tables.py` → `paper/tables/dev_main.tex` | `phase40/dev/records_37.jsonl`, `records_38.jsonl`, `pooled.jsonl` |
| Table S86 (`tab:dev-cover`: Coverage of three 95\% bootstrap intervals for the elasticity at the median point, one interval for each regre) | `phase40_tables.py` → `paper/tables/dev_cover.tex` | `phase40/dev/records_37.jsonl`, `records_38.jsonl`, `pooled.jsonl` |
| Table S87 (`tab:engel-main`: The food share on the three samples, all households) | `phase39_tables.py` → `paper/tables/engel_main.tex` | `phase39/runs.jsonl`, `splits.jsonl` |
| Table S88 (`tab:engel-expectations`: The seven expectations of the application to Engel curves, fixed before any model was fitted on the three samp) | `phase39_tables.py` → `paper/tables/engel_expectations.tex` | `phase39/runs.jsonl`, `splits.jsonl` |
| Table S89 (`tab:engel-halves`: The food share on five random splits of each sample in two halves, a and b: the procedure on each half, with i) | `phase39_tables.py` → `paper/tables/supp_engel_halves.tex` | `phase39/runs.jsonl`, `splits.jsonl` |
| Table S90 (`tab:p45-annual`: The bias of the price index, every estimator: annual bias at the three points) | `phase45_tables.py` → `paper/tables/p45_annual.tex` | `phase45/app.jsonl` |
| Table S91 (`tab:p45-cumulative`: The bias of the price index, wave by wave: cumulative bias since 2016 at the median point) | `phase45_tables.py` → `paper/tables/p45_cumulative.tex` | `phase45/app.jsonl` |
| Table S92 (`tab:p45-tests`: The bias of the price index: the tests of the linear, quadratic and translog forms and the check, in every unit) | `phase45_tables.py` → `paper/tables/p45_tests.tex` | `phase45/app.jsonl` |
| Table S93 (`tab:cf-constants`: Every constant that the procedure fixes) | by hand, `paper/tables/cf_constants.tex` | the code of the procedure |
| Table S94 (`tab:replication`: Where each table and figure comes from) | by hand, in `paper/sections/cf-supp-replication.tex` |  |
| The numbers in the text on the two simulation studies as specified (the sections `sec:full-design`, `sec:full-results`, `sec:supp-new-laws`, `sec:supp-check` and `sec:supp-second`) | by hand | `phase37/summary.md`, `expectations.md`, `posthoc.md`, `snr.md`; `phase38/summary.md`, `expectations.md`; the tables of the supplement |
| The numbers in the text on the comparison made after the two studies (the section `sec:dev`) | by hand, each checked against `phase40_tables.py --facts` | `phase40/dev/` |
| The numbers in the text on the application as first specified (the section `sec:supp-engel-first`) | by hand | `phase39/summary.md`, `expectations.md`; for the paragraph on shape, `phase39/shape.md`, written by `phase39_shape.py` (post hoc) |
| The standard errors in the captions of Figures S1 and S2 | by hand | `phase37/figures_se.md`, written by `phase37_figures_se.py` from the 971 samples (post hoc) |
| The other numbers in the text of the supplement that are not in a table | by hand | the files named for the paper; for the earlier application `phase36/enigh/*.md` and `phase37/seeds/report.md` |
| Figure S1 (`fig:p44-ratio-n`: The benchmark study: ratios of the median function error of the procedure to that of its rivals by sample size, for the truths run at both 2,000 and 8,000 households) | `phase44_tables.py` → `paper/figures/p44_ratio_n.pdf` (and `phase44/p44_ratio_n.png`) | `phase44/mc.jsonl` |
| Figure S2 (`fig:multi-cover`: Coverage of four 95\% intervals for the expenditure elasticity at the median household, by truth, 2,000 households, the procedure without the symbolic searches) | `phase42_tables.py` → `paper/figures/multi_cover.pdf` | `phase42/mc.jsonl` |
| Figure S3 (`fig:multi-ratio`: Ratio of the median function error of the procedure, without the symbolic searches, to that of the polynomial with products chosen by BIC and to that of the spline of its first step, by sample size) | `phase42_tables.py` → `paper/figures/multi_ratio_n.pdf` | `phase42/mc.jsonl` |
| Figure S4 (`fig:new-d`: Median errors over the number of regressors, in the five designs in which the control-function condition holds) | `phase37_figures.py` → `paper/figures/new_curve_d.pdf` | the 971 samples |
| Figure S5 (`fig:new-n`: Median errors over the sample size, in the base design with = 1 and d = 1, 2, 3 pooled (54 samples for each po) | `phase37_figures.py` → `paper/figures/new_curve_n.pdf` | the 971 samples |

Tables that the supplement no longer prints. The scripts named still write their files (the last was set by hand and is
gone with its section); the numbers that the text keeps are checked against the outputs in the last column:

| Table (label and caption it had) | Written by | From |
|---|---|---|
| (`tab:new-lawci`: The parts of the ten expectations with 95\% intervals over laws: 2,000 draws of the 54 laws with replacement, ) | `phase37_posthoc.py` → `paper/tables/supp_new_posthoc.tex` | the 971 samples |
| (`tab:new-recall`: Recall: samples in which the true form is among the candidates, in the five designs in which the control-funct) | `phase37_posthoc.py` → `paper/tables/supp_new_posthoc.tex` | the 971 samples |
| (`tab:new-gap`: The development samples and the evaluation in the same designs (n = 500, 1,000, 2,000, = 1): median function e) | `phase37_posthoc.py` → `paper/tables/supp_new_posthoc.tex` | the 971 samples |
| (`tab:new-fail`: The design in which the control-function condition fails (heteroskedastic first stage): median errors by group) | `phase37_posthoc.py` → `paper/tables/supp_new_posthoc.tex` | the 971 samples |
| (`tab:cfdev-baselines`: Baselines that use the control function, on the samples of the evaluation (development, computed after its res) | `phase37_cfdev_tables.py` → `paper/tables/supp_cfdev_baselines.tex` | `phase37/cfdev/` |
| (`tab:cfdev-intervals`: Coverage (\%) of nominal 95\% intervals for the elasticities, one interval for each regressor, on the samples ) | `phase37_cfdev_tables.py` → `paper/tables/supp_cfdev_intervals.tex` | `phase37/cfdev/` |
| (`tab:cfdev-check`: The check of the control-function condition (Section~sec:cf-tests) on the samples of the evaluation: the share) | `phase37_cfdev_tables.py` → `paper/tables/supp_cfdev_check.tex` | `phase37/cfdev/` |
| (`tab:engel-units`: The other shares and the food share by children: the selected formula, the two tests, the check and what is re) | `phase39_tables.py` → `paper/tables/supp_engel_units.tex` | `phase39/runs.jsonl`, `splits.jsonl` |
| (`tab:engel-elast`: The expenditure elasticity at the median household of the whole sample (x = 1), every unit) | `phase39_tables.py` → `paper/tables/supp_engel_elast.tex` | `phase39/runs.jsonl`, `splits.jsonl` |
| (`tab:engel-quartiles`: The share and the expenditure elasticity of the reported estimate at the quartiles of total expenditure of the) | `phase39_tables.py` → `paper/tables/supp_engel_quartiles.tex` | `phase39/runs.jsonl`, `splits.jsonl` |
| (`tab:engel-textbook`: The two textbook forms on every unit, estimated like any candidate: p-values of the lack-of-fit test and of th) | `phase39_tables.py` → `paper/tables/supp_engel_textbook.tex` | `phase39/runs.jsonl`, `splits.jsonl` |
| (`tab:engel-split`: The sample split on the same fifteen splits, in both directions: the candidates are those of the procedure on ) | `phase39_tables.py` → `paper/tables/supp_engel_split.tex` | `phase39/runs.jsonl`, `splits.jsonl` |
| (`tab:app-main`: Engel curves on ENIGH 2022, 32,007 households: the formula with the smallest BIC for each budget share, the p-) | `phase36_enigh_table.py` → `paper/tables/app_main.tex` | `phase36/enigh/` |
| (`tab:app-textbook`: The textbook form with the smallest BIC for each budget share, all households) | `phase36_enigh_table.py` → `paper/tables/supp_app.tex` | `phase36/enigh/` |
| (`tab:app-halves`: The procedure on each half of the sampling units: the formula with the smallest BIC, its tests, what is report) | `phase36_enigh_table.py` → `paper/tables/supp_app.tex` | `phase36/enigh/` |
| (`tab:app-size`: One more member in the household: change of the budget share, in points of the budget, at the median expenditu) | `phase36_enigh_table.py` → `paper/tables/supp_app.tex` | `phase36/enigh/` |
| (`tab:app-check`: The check of the control-function condition: p-values of the J test of the instruments' moments at the control) | `phase36_enigh_table.py` → `paper/tables/supp_app.tex` | `phase36/enigh/` |
| (`tab:sens`: three fixed choices of the first-formula rule changed one at a time, on 324 samples) | `phase37_sens.py`; the table was set by hand and is not in the paper | `phase37/sens/report.md` |

The record (`paper/record.tex`, 72 pages) has the model (Section 2), the theory (Section 3), the implementation
(Section 4), the selection among economic functional forms with several regressors: the library, the procedure P
and the designs of its two evaluations (Section 5, `sec:library`, `paper/sections/library.tex`), the results of
those two evaluations (Section 6, `sec:curves`, `paper/sections/curves.tex`), a selection and a verdict that use the
distance of a formula from the first step, with their two tests on new samples and a third test, of what to report
where the verdict is withheld (Section 7, `sec:amendment`,
`paper/sections/amendment.tex`: the rule and the design in Section 7.1, the results in Section 7.2, the second
test, where the control-function condition fails, in Section 7.3, the extended first step behind a test of that
condition, with its test on new samples, in Section 7.4, the two rules applied after the fact to the Engel
curves with two regressors in Section 7.5, what the tests do not cover in Section 7.6), the
six evaluations with one regressor
(Section 8, `sec:evaluations-d1`, `paper/sections/evaluations-d1.tex`: the first five in Section 8.1, the sixth and
its replication on independent draws in Section 8.2, what they establish in Section 8.3), the applications
(Section 9, `sec:apps-main`, `paper/sections/applications-main.tex`), the conclusion with the limitations
(Section 10, `sec:limits`, `paper/sections/limits.tex`) and the proofs of its results (Appendix A). The record supplement
(`paper/record-supplement.tex`, 176 pages) has the remarks and discussion that go with the results of the record, with the
numerical audits of the report (Section S1, `paper/sections/supp-theory-main.tex`), and further theory with its
proofs (Sections S2 to S4); the two evaluations of P in detail (Section S5, `paper/sections/supp-curves.tex`); the
five earlier evaluations in full: the first (Section S6, `paper/sections/confirmatory.tex`) with the analyses made
after its results were read, the table by law and the interval experiment (Section S7,
`paper/sections/supp-first.tex`) and the two bands for the function (Section S8, `paper/sections/supp-bands.tex`),
the second (Sections S9 and S10, `second.tex` and `supp-second.tex`), the third and the fourth (Section S11,
`third.tex`) and the fifth (Sections S12 and S13, `fifth.tex` and `supp-fifth.tex`); the re-analysis of their
records (Section S14, `paper/sections/supp-reanalysis.tex`); the sixth evaluation in full (Section S15,
`paper/sections/supp-sixth-full.tex`), further results of it (Section S16) and its replication with independent
draws (Section S17), both in `paper/sections/supp-sixth.tex`; the experiments on which the method was developed:
the evaluation of the four sources pooled (Section S18) and the comparisons that led to the components
(Section S19), which is not the order of the phases; the applications in full (Section S20,
`paper/sections/supp-applications.tex`); and additional tables (Section S21).

**The printed numbers of the record changed in five earlier builds.** In what follows and in the two tables below, "Paper" and "Supplement" are the documents now called the record and the record supplement; their numbers did not change when they were renamed. The labels did not change, except that `tab:earlier` and
`tab:sixth-replication` no longer exist. From the build of 67 and 174 pages to the present one, of 72 and 176, no
printed number changed: the record gained paragraphs and sentences in its introduction and in Sections 6.1, 6.4, 6.5,
7.1, 7.2, 7.6 and 10, and the record supplement a paragraph and Table S101 (`tab:supp-strength`) at the end of its Section
S21. From the build of 66 and 174 pages to that of 67 and 174, no
printed number changed: Section 7.5 gained two paragraphs and the title "The rules on the Engel curves, after the
fact" (it was "The rule on the Engel curves, after the fact"), and its closing sentence, now a paragraph of its own,
covers both rules; Section 7.4 gained sentences and the last sentence of a paragraph of Section 7.6 changed; the title
pages have the present title of the record and the date 19 December 2026. After that, with the page counts unchanged, the record gained Table 2 (`tab:curves-arms`, the arms of the first
evaluation on listed laws, written by `phase36_arms_table.py`) and the paragraph "The arms" of Section 6.1, so that its
Tables 2 to 12 became Tables 3 to 13, and its abstract was shortened to 259 words; the numbers of the record supplement did
not change. From the build of 61 and 174 pages to that
of 66 and 174, the
record gained Section 7.4 (`sec:amend-ext`, the test of the extended first step) with its Table 9 (`tab:amend-ext`, now Table 10),
so that its Sections 7.4 and 7.5 (`sec:amend-app`, `sec:amend-limits`) became Sections 7.5 and 7.6 and its Tables
9, 10 and 11 (`tab:evaluations-d1`, `tab:enigh-main`, `tab:enigh2`) became Tables 10, 11 and 12 (now 11, 12 and 13); the numbers of the
record supplement did not change, and its Table S100 gained a row. From the build of 59 and 174 pages to that of 61 and 174, the
record gained Section 7.3 (`sec:amend-het`, the test of the distance rule on new heteroskedastic samples) with its
Table 8 (`tab:amend-het`, now Table 9) and Section 7.4 (`sec:amend-app`, the rule on the Engel curves after the fact, without a
table), so that its Section 7.3 (`sec:amend-limits`) became Section 7.5 (now 7.6) and its Tables 8, 9 and
10 (`tab:evaluations-d1`, `tab:enigh-main`, `tab:enigh2`) became Tables 9, 10 and 11 (now 11, 12 and 13); the numbers of the record supplement
did not change, and its Table S100 gained a row. From the build of 55 and 174 pages to that of 59 and 174, the
record gained Section 7 (`sec:amendment`, the test of the distance rule on new samples) with its Tables 6 and 7 (now 7 and 8), so
that its Sections 7, 8 and 9 became Sections 8, 9 and 10 and its Tables 6, 7 and 8 became Tables 8, 9 and 10 (now
11, 12 and 13); the numbers of the record supplement did not change. From the build of 51 and 150 pages to the present one, the
record gained Sections 5 and 6, its sections on the evaluations with one regressor were shortened into Section 8, and
the sixth evaluation in full and four tables and a figure moved to the record supplement:

| Build of 51 and 150 pages | Present build (72 and 176 pages) |
|---|---|
| Paper, Section 5 (the five earlier evaluations) with Table 2 (`tab:earlier`) | Paper, Section 8.1, with Table 11 (`tab:evaluations-d1`), which also has the sixth evaluation |
| Paper, Section 6 (the sixth evaluation; 6.1 to 6.6 and 6.8) with Tables 3 and 4 (`tab:sixth-errors`, `tab:sixth-verdict`) | Supplement, Section S15 (S15.1 to S15.7) with Tables S46 and S47; a summary in the record's Sections 8.2 and 8.3 |
| Paper, Section 6.7 (the replication) with Table 5 (`tab:sixth-replication`) | Paper, the second paragraph of Section 8.2; the table is not printed, and the record supplement's Table S56 has the expectations of the replication |
| Paper, Section 7 (the applications; 7.1 to 7.4) | Paper, Section 9 (9.1, 9.2, 9.3 and 9.5); Section 9.4 is new |
| Paper, Section 8 (the limits) | Paper, Section 10 |
| Paper, Table 1 (`tab:departures`) | Supplement, Table S5 |
| Paper, Table 6 (`tab:enigh-main`) | Paper, Table 12 |
| Paper, Tables 7 and 8 (`tab:enigh-searches`, `tab:enigh-unc`) and Figure 1 (`fig:enigh-forms`) | Supplement, Tables S93 and S94 and Figure S6 |
| Supplement, Sections S5 to S13 | Sections S6 to S14 |
| Supplement, Sections S14 to S19 | Sections S16 to S21; old S18.7 and S18.8 are S20.8 and S20.9 |
| Supplement, Table S5 | Table S6 |
| Supplement, Tables S6 to S34 | Tables S17 to S45 |
| Supplement, Tables S35 to S73 | Tables S48 to S86 |
| Supplement, Table S74; Tables S75 to S80 | Table S92; Tables S95 to S100 |
| Supplement, Figures S1 to S3 | Figures S3 to S5 |

New since the build of 51 and 150 pages: Sections 5, 6 and 7 and Section 9.4, Tables 1 to 10 and 13 and Figures 1 to 3
of the record; Section S5, Section S20.7, Tables S7 to S16, S87 to S91 and S101 and Figures S1, S2 and S7 of the record supplement.

In the build before that one, of 69 and 73 pages, the five evaluations were Sections 5 to 8 of the record and the
applications its Section 9. What was where, with the numbers of the present build:

| Build of 69 and 73 pages | Present build (72 and 176 pages) |
|---|---|
| Paper, Section 5 (the first evaluation; 5.1 to 5.6) | Supplement, Section S6 (S6.1 to S6.6) |
| Paper, Section 6 (the second evaluation) | Supplement, Section S9 |
| Paper, Section 7 (the third and the fourth; 7.1 to 7.5) | Supplement, Section S11 (S11.1 to S11.5) |
| Paper, Section 8 (the fifth; 8.1 to 8.6) | Supplement, Section S12 (S12.1 to S12.6) |
| Paper, Section 9 (the applications; 9.1 to 9.4) | Paper, Section 9 (9.1, 9.2, 9.3 and 9.5), rewritten on the runs of Phase 20; the functionals of old Section 9.3 are also in the record supplement's Section S20.4 |
| Paper, Tables 2 and 3 (designs, laws) | Supplement, Tables S17 and S18 |
| Paper, Tables 4, 5 and 6 (`tab:conf-error`, `tab:conf-verdict`, `tab:conf-recovery`) | Supplement, Tables S19, S20 and S21 |
| Paper, Tables 7 and 8 (`tab:second-laws`, `tab:second-results`) | Supplement, Tables S29 and S30 |
| Paper, Tables 9 and 10 (`tab:third-results`, `tab:fourth-results`) | Supplement, Tables S33 and S34 |
| Paper, Tables 11 to 14 (`tab:fifth-results`, `tab:fifth-verdicts`, `tab:fifth-baselines`, `tab:fifth-size`) | Supplement, Tables S35 to S38 |
| Paper, Table 15 (`tab:enigh-main`) | Paper, Table 12 |
| Paper, Table 16 (`tab:enigh-use`) | Supplement, Table S81 |
| Paper, Figure 1 (`paper/figures/enigh_food.pdf`) | Supplement, Figure S5 (`fig:enigh`) |
| Supplement, Sections S5, S6, S7, S8 | Sections S7, S8, S10, S13 |
| Supplement, Sections S9, S10, S11, S12 | Sections S18, S19, S20, S21; old S11.1 to S11.5 are S20.1, S20.2, S20.3, S20.8 and S20.9 |
| Supplement, Tables S1 to S7 | Tables S22 to S28 |
| Supplement, Tables S8 and S9; S10 and S11 | Tables S31 and S32; S39 and S40 |
| Supplement, Tables S12 to S31 | Tables S61 to S80 |
| Supplement, Tables S32 to S37 | Tables S95 to S100 |
| Supplement, Figures S1 to S3 | Figures S3 to S5 |

Sections S1 to S4 kept their numbers through both changes; the subsections of Section S1 are S1.1 to S1.15, of
which S1.1, S1.7 to S1.9, S1.12 and S1.15 hold results of Phases 18 to 22. Each table and figure of the record and the record
supplement, by its printed number and its LaTeX label:

**The record**

| In the record | Summary file that holds its numbers | README section |
|---|---|---|
| Section 3.4 (`sec:prop5`), the sentence that the simulations report the untrimmed error next to the trimmed one | `phase13_untrimmed.py --report` → `phase13/untrimmed.md`; the record supplement's Section S6.3 has the counts | §12.12 |
| Sections 5.1 to 5.4 (`sec:library`, `paper/sections/library.tex`: the motivation, the model with several regressors, the library and the procedure P) | definitions, with no computation of their own: the library is `src/symiv/library_compose.py`, the templates `src/symiv/templates_multi.py`, and the procedure the docstring of `experiments/phase26.py` | §12.23 |
| Section 5.5 (`sec:lib-design`) and Section 5.6 (`sec:lib-strength`): the designs and the expectations of the two evaluations | the docstrings of `experiments/phase26.py` and `phase27.py`, committed before the samples were analysed; the laws: `phase26/laws.json` and `phase26/summary.md` §0; the first-stage R² and F of each level: `phase27/draws_check.md` and `phase27/summary.md` §0. The record supplement's Section S5 quotes the expectations in full | §12.23, §12.24 |
| Table 1 (`tab:curves-listed`: listed laws, the median function, derivative and elasticity errors of P, of the oracle and of the best nonparametric baseline of each cell, with the samples in which P is closer) and Section 6.1 (`sec:curves-listed`) | `phase26_tables.py` → `paper/tables/curves_listed.tex`, from `phase26/analysis.jsonl`; the same medians and paired counts in `phase26/summary.md` §1 (function), §3 (derivative) and §5 (elasticity over the interior points), group A; the oracle and the arms in §8, the true form among the candidates and selected in §9, returns to scale in §6, the arm O in §8; the parts of E1 to E5 and E7 in `phase26/expectations.md`. Counts that pool cells (P closer than the control function at each n over d = 2 and 3; the true form selected in 75, 89 and 172 of 216 samples) are sums of rows of the summary; the numbers of the text are copied into the source by hand | §12.23 |
| Figure 1 (`fig:curves-n`: the median function error against n, by group and d) and Figure 2 (`fig:curves-d`: against d at n = 1,000) | `phase26.py --part figures` → `phase26/figures/curve_n_error.pdf` and `curve_d_error.pdf`, copied to `paper/figures/` (§5.8); the medians drawn are those of `phase26/summary.md` §1 | §12.23 |
| Table 2 (`tab:curves-arms`: listed laws, the median function and elasticity errors of P, LT, T, the control-function spline and the oracle, the samples in which LT is closer than P and than the spline, and the samples in which P and LT select the form of the law) and the paragraph "The arms" of Section 6.1 | `phase36_arms_table.py` → `paper/tables/curves_arms.tex`, from `phase26/analysis.jsonl`, with nothing refitted; the medians are those of the record supplement's Tables S8 and S14; the script prints the pooled counts of the paragraph and of the abstract, the introduction and the conclusion (LT against P and against the spline over the 360 homoskedastic samples with d ≥ 2 and by n, in function and in elasticity; the true form selected by each arm; the heteroskedastic cell; groups B and C; O against P by d at n = 1,000). The arms were in the pre-specified design; no expectation was stated on these comparisons. The sentences of the paragraph on the mechanism (552, 316, 308, 288, 290, 256) ← `phase36/listfirst/exploratory.md`, Q2, and the bootstrap over laws and samples ← the same file, Q6, both from `phase36_listfirst.py --part tables` (exploratory), copied by hand | §12.23, §12.33 |
| Table 3 (`tab:curves-offlist`: laws on no list, the median function error of P, LT, ST, the control-function spline and the best nonparametric baseline, with the samples in which P is closer) and Section 6.2 (`sec:curves-offlist`) | `phase26_tables.py` → `paper/tables/curves_offlist.tex`, from `phase26/analysis.jsonl`; `phase26/summary.md` §1 (groups B and C), §8 (the arms) and §9 (the true form); the three parts of E6 in `phase26/expectations.md`. The recoveries of the form by law (105 on the two random laws of d = 3, 28 and 5 on one law each of d = 1 and d = 2) are not printed in the summary, which has them by cell (§9): they are counts over the rows of `phase26/analysis.jsonl` | §12.23 |
| Table 4 (`tab:curves-verdict`: the positive verdicts of P and those within 0.2, by group and d) and Section 6.3 (`sec:curves-verdict`) | `phase26_tables.py` → `paper/tables/curves_verdict.tex`, from `phase26/analysis.jsonl`; `phase26/summary.md` §10 has the same counts by cell; the totals by group and the two parts of E8 in `phase26/expectations.md`. The positive verdicts by law in group C and the median error of P with and without a positive verdict there (0.288 and 0.298) are not printed in the summary: they are counts over the rows of `phase26/analysis.jsonl` | §12.23 |
| Table 5 (`tab:curves-expectations`: the fourteen expectations E1 to E8 and W1 to W6, shortened, with their outcomes and the parts that fail) | `phase26_tables.py` → `paper/tables/curves_expectations.tex`: each expectation is scored by the code of its own specification on `phase26/analysis.jsonl` and `phase27/analysis.jsonl`, and the script checks the outcomes against `phase26/expectations.md` and `phase27/expectations.md` | §12.23, §12.24 |
| Section 6.4 (`sec:curves-strength`), Table 6 (`tab:curve-pi`: the curve over instrument strength) and Figure 3 (`fig:curves-pi`) | `phase26_tables.py` → `paper/tables/curve_pi.tex`, from `phase27/analysis.jsonl` and the rows of `phase26/analysis.jsonl` at d = 2, n = 1,000 and homoskedastic errors; `phase27/summary.md` §0 (the levels and the first-stage F), §1 (function error), §3 (derivative), §5 (elasticity), §8 (the arms and the oracle), §9 (the true form among the candidates and selected) and §10 (the verdicts; the 72 samples within 0.2 without a positive verdict are the sum of its last column); the parts of W1 to W6 in `phase27/expectations.md`. The figure: `phase27.py --part figures` → `phase27/figures/curve_pi_error.pdf`, copied to `paper/figures/` | §12.24 |
| Section 6.5 (`sec:curves-reading`: what the two evaluations show) | the sources of Sections 6.1 to 6.4; its last sentence points to Section 7 | §12.23, §12.24 |
| Section 7.1 (`sec:amend-rule`, `paper/sections/amendment.tex`: the rule, how it was chosen, and the design of the test) | the rule: `src/symiv/selection2.py` (`LAMBDA = 50`, `TAU = 0.1`, `LEVEL = 0.05`); how it was chosen: `phase29_rules.py` on `phase29/candidates.jsonl.gz` and `phase30/exploratory.md`, none of whose numbers the record reports; the design and the expectations: the docstring of `experiments/phase30.py`, committed before the samples were drawn (`299b481`); the check of the draws against the 4,752 samples and fresh samples of the two evaluations: `phase30/draws_check.md`; the definition of the J test: `symiv.selection.score` and `symiv.gmm.pilot_weight`, and its rejection rate at the true form (14.5%, 5.4% and 4.0% at d = 1, 2 and 3): `phase36/listfirst/exploratory.md`, "The J test of the records and its rejection rate at the true form" (exploratory) | §12.26, §12.27, §12.33 |
| Table 7 (`tab:amend-expectations`: the seven expectations C1 to C7, shortened, with their outcomes) | set by hand from `phase30/expectations.md`, which `phase30.py --part analysis` writes with the functions `C1` to `C7` of the specification; no script writes the table | §12.27 |
| Table 8 (`tab:amend-positive`: the samples of the main cells with a positive verdict, by group and d: their number, those in which the formula is closer than the spline, and the median function, derivative and elasticity errors of the formula and of the spline) | set by hand from `phase30/summary.md`, the table "Where V2 is positive: the formula beside the spline" (the rows of groups A, B and C by d, "group A, d >= 2" and "all main cells"); the denominators of the column "positive" and the row of group C at d ≥ 2 (0 of 144) from the table "Main cells, by group and d"; no script writes the table | §12.27 |
| Section 7.2 (`sec:amend-results`: the verdict, what a positive verdict is worth, the selection, the reported estimate) | `phase30/expectations.md` (the counts of C1 by group; C2 to C7) and `phase30/summary.md`: "Main cells, by group and d" (the positive verdicts, the true form selected under each rule, the medians of both selections, of the spline and of the reported estimate, the paired counts), "Main cells, by d and n (all groups)" (the three errors at d = 1 and n = 500), "Weak cells" and "Records" (the same candidate selected in 338 of 792 samples). The comparisons with the verdict of P (77%; 81 of 360 samples outside the class at d ≥ 2, 29 of them within 0.2; 3 of 432 with weak instruments) are from `phase26/summary.md` §10, `phase26/expectations.md` and `phase27/expectations.md`. The laws of the three errors are not printed in the summary: they are in `phase30/candidates.jsonl` (the field `law` of the samples of groups B and C at d = 1 and n = 500 in which `symiv.selection2.verdict2` is positive and the error of the selected candidate is above 0.2). The paragraph "Base rates": `phase36/listfirst/exploratory.md`, Q4, from the same 648 records (exploratory). The numbers are copied into the source by hand | §12.27, §12.33 |
| Section 7.3 (`sec:amend-het`: the second test, where the control-function condition fails) | the first paragraph, on the 324 used heteroskedastic samples of Phase 26 (22 of 108 and none of 216; farther in 63 and closer in 34): `phase31/exploratory.md` (← `phase31.py --part exploratory`, from `phase29/candidates.jsonl`; not evidence). The design and the expectations: the docstring of `experiments/phase31.py`, committed before the samples were drawn (`7da503e`); no array in common with an earlier sample: `phase31/draws_check.md`. The results: `phase31/expectations.md` (H1 to H5) and `phase31/summary.md`: "By group and d" (the positive verdicts by d; the true form selected, the medians and the paired counts of the two selections in groups A and B; the medians of the original selection and of the spline in group A), "Where V2 is positive: the formula beside the spline" (11 of 11; 0.034 against 0.088; 0.006 against 0.237) and "The verdict of P on the same samples" (64 of 216 with 45 within 0.2; 12 of 72 with 2 in group C). The 61 samples in which the rule reports the spline are the 72 of group A less its 11 positives. The comparison with the first test (38% and 83%) is from `phase30/expectations.md`, C4. The numbers are copied into the source by hand | §12.28 |
| Table 9 (`tab:amend-het`: the five expectations H1 to H5, shortened, with their outcomes) | set by hand from `phase31/expectations.md`, which `phase31.py --part analysis` writes with the functions `H1` to `H5` of the specification; no script writes the table | §12.28 |
| Section 7.4 (`sec:amend-ext`: what to report where the verdict is withheld, an extended first step behind a test) | the rule: `src/symiv/extcf.py` (`LEVEL_LM = 1e-4`; the products v_j z_k and v_j (z_k² − 1)). How it was chosen: `phase33/exploratory.md` (← `phase33_explore.py --part rules`; exploratory, on the 3,384 used samples, not evidence): "Summary: every rule tried" and "The rules, one by one". The design and the expectations: the docstring of `experiments/phase34.py`, committed before the samples were drawn (`f22e4c1`); no array in common with an earlier sample: `phase34/draws_check.md`. The results: `phase34/expectations.md` (N1 to N6, F1 to F7) and `phase34/summary.md`: "Part F: the procedure P with its searches, the distance rule and R3" (211 of 216 and the medians 0.142 against 0.214 at the strong level; 0.090 against 0.178 on listed laws; 0.139 against 0.200 and 0.288 outside the class, with no formula beyond 0.2; 165 of 216 closer and 23 farther with medians 0.125 against 0.140 at half strength; LM2 rejecting in 4 of 216 homoskedastic samples with medians 0.102 and 0.098; 42 against 23 on listed laws and 0.228 against 0.139 for laws of the class on no list), "Part F: the distance rule and the verdict of P on the same samples", `het50` (the distance verdict positive in 11 of 72 samples on listed laws, in no other, and right in all 11; the verdict of P positive in 15 of 72 outside the class with 2 within 0.2), "Part N: the first step alone" (21 of 648 homoskedastic rejections, the gated estimate farther in 20; the extended estimate without the test farther in 587 of 648; the sign form 0.381 against 0.157 and 648 of 648; the even form 496 closer and 133 farther, and 27 closer and 34 farther at n = 500 and d = 3; half strength at n = 500: 103 of 216 rejections, 71 closer and 32 farther) and "Part F: Q4" (35 of 36 formulas within 0.2). The exploratory draws at a fifth of the strong level (14 of 108 rejections, farther in 12): `phase33/exploratory.md`, "The first step alone under other failures of the control-function condition", the row `het0.1`, `all`, gives the rejections of LM2 (13% of 108, that is 14); that the estimate behind LM2 is then farther in 12 and closer in 2 is computed from `phase33/nonpar.jsonl` (the fields `LM2`, `df2`, `err_x2` and `err_cf`) and stated in the docstring of `phase34.py`, and no committed table prints it: the last column of that table is for the test and the estimate with the linear products only (4 closer, 18 farther among 22 rejections). The sentences on the test rejecting where the condition holds, added after the test and not specified in advance: `phase35/null.md` §6 (← `phase35_enigh2_extcf.py --part toy`, from `phase35/toy.jsonl`): at n = 3,000 the rows of noise 0.03, 0.1 and 0.3, column "Adapted: rejects (all)" (40, 12 and 0 of 40), the column "sd of 0.6 (v − v̂)" (0.0223) and the table of the diagnosis (the true shock: 0 of 40 in every row; the three richer bases: 39, 39 and 40 of 40 at noise 0.03). The record gives the counts of the adapted test with 4 degrees of freedom (40, 12 and 0 of 40) and those of the rule of this section, with 8 (40, 9 and 0, column "Frozen: rejects (all)"); the diagnosis with the true shock was computed for the adapted statistic only, as the record says (§8). The 3% of rejections where the condition holds: `phase34/expectations.md`, N1. The numbers are copied into the source by hand | §12.30 to §12.32 |
| Table 10 (`tab:amend-ext`: the thirteen expectations N1 to N6 and F1 to F7, shortened, with their outcomes) | set by hand from `phase34/expectations.md`, which `phase34.py --part analysis` writes with the functions `N1` to `F7` of the specification; no script writes the table | §12.31 |
| Section 7.5 (`sec:amend-app`: the two rules on the Engel curves with two regressors, after the fact; post hoc, with no table) | The distance rule (the first four paragraphs): `phase32_enigh2_distance.py --part report` → `phase32/summary.md`: §1 (the verdict positive for 1 of 8 shares; food at home: p = 0.51, distance 0.076; food away from home: distance 0.159; the same function for 5 of 8), §2 (none of 81 candidates within 0.1; no candidate passing both conditions for the other six shares), §3 (0 of 16 half-sample runs; food at home on the halves: distances 0.090 and 0.064, p = 0.047 and 0.004), §4 (elasticities 0.447 and 0.453; 2.00 and 1.78), §5 (household-size effects −0.104 and −0.064; the sign of the spline's effect on the two halves, which differs for five shares) and §8 (rejected on the other half: the spline in 11 of 16 runs, the formula of P in 12, the distance-selected formula in 11, which are 16 less the counts "not rejected" of its last line). The 32,007 households: `phase28/summary.md`. The extended first step (the paragraph "The extended first step on the same data" and the next): that the rule is not defined here, `phase35/check.jsonl` (← `phase35_enigh2_extcf.py --part check`) and the opening of `phase35/summary.md`; the calibration, `phase35/null.md` (← `--part null`): the reading rule at its head, §2 (scheme A, the wild bootstrap by sampling unit: 0 of 200 rejections at 1e-4 on all households and 1 of 200 on the first half; 9.0% at a nominal 5% on all households), §5 (x2 farther from the truth than the spline in 153 of 200 draws of scheme A on all households) and "Limits of this calibration"; the application, `phase35/summary.md` (← `--part report`): §1 (rejections for energy, public transport and communications on all households and in 3 of 16 half-sample runs; food at home p = 0.0003; the largest rise in R², 0.00238), §2 (x2 − spline 0.167, 0.294 and 0.249 for the three shares on all households), §3 (elasticities 0.908 against 0.879, 0.519 against 0.471 and 1.217 against 1.203; the gap between the halves smaller for x2 for 6 of 8 shares, medians 0.040 and 0.058), §4 (the household-size effect: the gap smaller for 5 of 8, medians 0.0681 and 0.0656; food at home on all households +0.0095, −0.0635 and −0.1043) and §6 (rejected on the other half: x2 in 12 of 16 runs and the spline in 11; 2 and 1 in the three runs where the test rejects on the fitting half). The record states the two scopes: 0.17 to 0.29 over the three runs on all households and 0.20 to 0.31 over the three half-sample runs in which x2 is reported; a rise of the R² of at most 0.0019 on all households and 0.0024 over all 24 runs; and a median gap of the household-size effect that is not smaller for x2 (0.068 against 0.066). The numbers are copied into the source by hand | §12.29, §12.32 |
| Section 7.6 (`sec:amend-limits`: what the tests do not cover) | `phase30/summary.md` (the positive verdicts and the true form selected in group A at d = 2 and 3; group B at d = 3; group C at d = 1). The paragraph on the control-function condition: the sources of Sections 7.3 and 7.4; that the rule as tested is not defined with an exogenous regressor and was applied to the Engel curves in an adapted form and after the fact only: `phase35/check.jsonl` and Section 7.5. The counts at the two weakest instrument levels (16 of 216, 7 within 0.2): `symiv.selection2` applied to the lines of `phase29/candidates.jsonl.gz` with `phase` 27 and π = 0.15 and 0.25; no committed file prints them. The last sentence, on the applications: Section 7.5. "One regressor outside the class": for the recomputation on the one-regressor evaluations `phase36/listfirst/exploratory.md`, Q7. "Listed forms first": the same file, Q3, and `phase36/listfirst/rules.jsonl`; the 73 to 92% and the 17% of the gate on the J test alone are the largest share over the three regimes (odd half) of the family `L-J(a)` with the fallback `cf` at the levels 0.1 to 0.01 and at 0.7, and the shares at the other levels are in the same rows (§8). "Intervals after selection": `phase36/inference/results.md` §0 to §2, §6 to §9 and §11; its 0.94 to 1.03 is the median robust standard error over the standard deviation of the estimates in `verify.jsonl`, which no committed file prints (`results.md` §11 has the mean, 0.95 to 1.08; §8). All exploratory, on used samples, and copied by hand | §12.26 to §12.33 |
| Section 8 (`sec:evaluations-d1`, `paper/sections/evaluations-d1.tex`) and Table 11 (`tab:evaluations-d1`: the six evaluations with one regressor, their designs, samples and seeds, and the expectations on the primary outcomes with the pre-specified counts) | set by hand from the summaries of the six evaluations: `phase12/summary.md` §2, §5 and §7 with `phase12/DECISION.md`; `phase14/summary.md`; `phase15/summary.md` §1; `phase16/summary.md` §1; `phase17/summary.md` §1; `phase18/expectations.md`, the sections "P1" to "P3"; the seeds as in `phase21/chronology.md` §1 and §2 and `phase18/byseed.md`. A comment at the end of each line of the source names the file of the record supplement that holds the number; the sources of each count are those of the rows of Sections S6, S9, S11, S12 and S15 below. No script writes the table | §12.11, §12.13 to §12.17 |
| Section 8.1 (`sec:earlier`: the first five evaluations) | the summaries named in the row above; its last sentence, on the templates alone: `phase21_reanalysis.py --part report` → `phase21/summary.md` §3, a summary of the record supplement's Section S14 | §12.11, §12.13 to §12.16, §12.20 |
| Section 8.2 (`sec:sixth` and `sec:sixth-replication`: the sixth evaluation and its replication) | the sixth: `phase18_expectations.py --part report` → `phase18/expectations.md`, the sections "P1" to "P3" and "S1" to "S12"; the draws that the laws of a seed share: `phase18_byseed.py` → `phase18/byseed.md`; the replication: `phase24.py --part expectations` → `phase24/expectations.md`. The record supplement's Sections S15 and S17 have both in full | §12.17, §12.22 |
| Section 8.3 (`sec:evaluations-d1-summary`: what the six evaluations establish) | `phase18/summary.md` §1.1 and §1.2 (the errors and the paired comparisons), §3 (the verdict) and §5 (the baselines); `phase24/summary.md` §1, §2.1 and §2.3 (the errors, the paired comparisons and the derivative), §4 (the verdict), §5 (the true form) and §6 (the elasticity); the numbers are copied into the source by hand | §12.17, §12.22 |
| Section 9.1 (`sec:apps-engel`, Engel curves: design and a small sample) | `phase6/engel.md`; with the candidates of the method: `phase12/apps.md` §1 | §12.5, §12.11 |
| Table 12 (Engel curves on ENIGH, `tab:enigh-main`) and Section 9.2 (`sec:apps-enigh`) | the same sources as Tables S77 and S78 of the record supplement: the method's selection on all households and its three verdicts from `phase12/apps.md` §2 (`phase12/apps_enigh.jsonl`); the share of zeros, the verdicts of the pool and the tests of the Working–Leser and quadratic forms from `phase10/enigh.md` (`phase10/enigh.json`). No script writes the table; its rows are assembled from those two files | §12.9, §12.11 |
| Section 9.2, the paragraph "Food at home" (five more searches and the pooled set) | `phase20_stability.py --part report` → `phase20/stability.md`; the record supplement has the table and the figure (Table S93 and Figure S6); the numbers are copied into the source by hand | §12.19 |
| Section 9.2, the paragraph "Checks" (a bounded violation of the exclusion restriction, the hold-out, other numbers of instruments and household sizes, the simulation calibrated to the survey) | `phase20/exclusion.md`; `phase10/enigh_holdout.md` with `phase11/checks.md` §3; `phase12/enigh_bases.md`; `phase11/calibrated.md`; summaries of the record supplement's Sections S20.2, S20.3 and S20.5, below | §12.9 to §12.11, §12.19 |
| Section 9.3 ("What the output is used for: functionals of the Engel curve", `sec:apps-use`) | `phase20_uncertainty.py --part report` → `phase20/uncertainty.md`; the functionals by sample and weighting from `phase17/enigh_use.md`; the numbers are copied into the source by hand. The record supplement's Table S94 and Section S20.4 have the tables | §12.19, §12.16 |
| Section 9.4 (`sec:apps-two`: Engel curves with two regressors, specified before the run) and Table 13 (`tab:enigh2`: for each of the eight shares, the verdict and the S statistic of P's selection on all households, the forms not rejected with the distinct functions among them, the elasticity and the household-size effect at the median household by P, by the forms not rejected and by the other seven estimators, and the two hold-out statistics of P's selection) | `phase28_tables.py` → `paper/tables/enigh2_main.tex`, from `phase28/runs.jsonl` and `phase28/analysis.jsonl`; the text quotes `phase28/summary.md` §1 to §4, the S statistics of the templates from `sets.P.checks` of the whole-sample rows of `runs.jsonl` (§6) and the figure from `phase28/figure.json` | §12.25 |
| Section 9.5 (`sec:apps-other`: orange juice and Angrist–Krueger in brief) | the sources of Sections S20.8 and S20.9 below; the covariances that allow dependence across weeks from `phase20/oj.md`, and the rank safeguard from `phase20/rank.md` | §12.5, §12.9, §12.10, §12.11, §12.19 |
| Section 10 (`sec:limits`), the paragraph "Limitations": the sentence on the minimization of the statistic of the report (a lower value for 22% of the forms, the verdict changed in 6 of 215 runs) | `phase19_audit.py --part report` → `phase19/audit.md` §2 and §3; the numbers are copied into the source by hand. The record supplement's Section S1.8 has the audit in full | §12.18 |
| The abstract, the introduction and Section 10: the figures of the two evaluations of P, of the two tests of the distance rule, of the test of the extended first step, of the six evaluations with one regressor, of the replication of the sixth and of the application with two regressors | `phase26/expectations.md` and `phase26/summary.md`; `phase27/expectations.md` and `phase27/summary.md`; `phase30/expectations.md` and `phase30/summary.md` for the first test of the distance rule (168 of 171, 0 of 144, 54 of 144, 0.013 against 0.138); `phase31/expectations.md` and `phase31/summary.md` for the second (four of five expectations; 11 of 11; 11 of 72; 12 of 72 with 2; 62 of 72); `phase34/expectations.md` and `phase34/summary.md` for the test of the extended first step (thirteen expectations on 3,240 and 648, that is 3,888, samples; 211 of 216 and 165 of 216; farther than the formula in 42 and closer in 23; 0.228 against 0.139); `phase18/summary.md` and `phase18/expectations.md` for the sixth; `phase24/expectations.md` and `phase24/summary.md` for its replication; for the earlier ones the summaries named in the row of Section 8; `phase28/summary.md`. The abstract has, of these, the figures of the two evaluations of P, of the first test of the distance rule and of the application with two regressors. The counts of the arm without searches (162 and 71 of 360, 266 against 138, 241 against 171, 483 of 540) are printed by `phase36_arms_table.py`; the $F$ of about 360 on a single linear instrument is $(n - 2)R^2/(1 - R^2)$ at $R^2 = 0.265$ and $n = 1{,}000$, computed from the design and not from the samples; the 587 of 590 of the one-regressor recomputation are in `phase36/listfirst/exploratory.md`, Q7, the 86% of the intervals on listed laws in `phase36/inference/results.md` §1, and the statement on resampled laws rests on Q6 of the first | §12.11 to §12.17, §12.22 to §12.25, §12.27, §12.28, §12.31 |

**The record supplement**

| In the record supplement | Summary file that holds its numbers | README section |
|---|---|---|
| Section S1 (`sec:supp-theory-main`: remarks and discussion for the results of the record) | no computation of its own in Sections S1.2 to S1.6 and S1.10 to S1.11. Sections S1.6 and S1.14 quote the distances of the fits of the selected form from `phase13/selfcheck.md` (0.066 and 0.074) and the measurements of `phase13/conditions.md` | §12.12 |
| Section S1.1 (`sec:supp-tm-criteria`), the rank safeguard applied to the saved runs | `phase20_rank.py --part report` → `phase20/rank.md` | §12.19 |
| Section S1.7 (`sec:supp-tm-stat`: the confidence set, the guarded statistic and the screened set) with Table S1 (size of three statistics, `tab:stat-size`) and Table S2 (their power, `tab:stat-power`) | `phase19_stat.py --part report` → `phase19/stat.md`, Part 2 for the two tables and Part 1 for the sets and the verdicts on the 216 saved runs; the rows are copied into the source by hand | §12.18 |
| Section S1.8 (`sec:supp-tm-audit`: an audit of the minimization) | `phase19_audit.py --part report` → `phase19/audit.md` | §12.18 |
| Section S1.9 (`sec:supp-tm-fullset`: whole accepted sets and functionals) and Table S3 (the positive verdict at three levels, `tab:fullset`) | `phase19_fullset.py --part report` → `phase19/fullset.md` §1; the rows are copied into the source by hand | §12.18 |
| Section S1.12 (`sec:supp-tm-units`: representation, units and the count of constants) | the units arm of the sixth evaluation: `phase18/summary.md` §6; recovery of the form at weights 0, 0.25, 0.5, 1 and 2 of the structure term: `phase13_weight.py` → `phase13/weight.md` | §12.17, §12.12 |
| Section S1.13 (`sec:supp-tm-constants`) and Table S4 (the tuning constants, `tab:constants`) | a list of the constants of the code with their values; the sensitivity to three of them: `phase17/sensitivity.md` | §12.16 |
| Section S1.14 (`sec:supp-tm-measured`) and Table S5 (departures of the procedure as run from the idealized one, `tab:departures`) | a list, with references to the sections where each difference is measured. The measurements it quotes: the pilot weight, poles and the envelope, and the starts from the true constants from `phase13_conditions.py --report` → `phase13/conditions.md` §1 to §3; the distances of the scored fit and of the S-minimizing fit of the selected form from the reference function (0.07 and 0.08 in the 371 concordant runs) from `phase13_selfcheck.py --report` → `phase13/selfcheck.md`. The record's Section 3.6 (`sec:impl-theory`) discusses three of its rows | §12.12 |
| Section S1.15 (`sec:supp-tm-check`: the reduced-form check) and Table S6 (the amended verdicts with the check as coded and with the stable version, `tab:stable`) | `phase22_stable.py --part report` → `phase22_checks/stable.md` ("Summary" and the sections by group); for the sixth evaluation, `phase18/expectations.md`, the section on the stable version; the rows are copied into the source by hand | §12.21 |
| Section S5.1 (`sec:supp-curves-design`, `paper/sections/supp-curves.tex`: the design of the evaluation over d and n, with its expectations quoted in full) and Table S7 (the 27 laws, `tab:lib-laws`) | the docstring of `experiments/phase26.py`; the laws and the lists that reproduce each: `phase26/laws.json` and `phase26/summary.md` §0; the check of the draws: `phase26/draws_check.md`. The table is set in the source by hand | §12.23 |
| Section S5.2 (`sec:supp-curves-results`): Tables S8 to S10 (`tab:supp-curves-error-A`, `-B`, `-C`: the median function error of every arm and baseline by cell, for the listed laws, the laws of the class on no list and the laws outside the class), Tables S11 to S13 (`tab:supp-curves-deriv-A`, `-B`, `-C`: the derivative error) and Tables S14 to S16 (`tab:supp-curves-elastrms-A`, `-B`, `-C`: the elasticity error over the interior points); Figures S1 and S2 (`fig:supp-curves-n-deriv`, `fig:supp-curves-d-deriv`: the median derivative error against n and against d) | `phase26_tables.py` → the nine files `paper/tables/supp_curves_{error,deriv,elast_rms}_{A,B,C}.tex`, from `phase26/analysis.jsonl`; the same medians in `phase26/summary.md` §1, §3 and §5, with those of the arms in §8. The figures: `phase26.py --part figures` → `phase26/figures/curve_n_deriv.pdf` and `curve_d_deriv.pdf`, copied to `paper/figures/` (§5.8) | §12.23 |
| Section S5.3 (`sec:supp-curves-strength`: the design of the evaluation over the strength of the instruments, with its expectations quoted in full) | the docstring of `experiments/phase27.py`; the check of the draws and the first-stage R² of each level: `phase27/draws_check.md` | §12.24 |
| Table S17 (designs, `tab:designs`), Table S18 (laws, `tab:laws`), at the head of Section S6 | definitions: `src/symiv/dgp/designs.py` (D1–D9) and `src/symiv/dgp/laws.py` (the laws, the held-out ones included); `experiments/phase9.py` names the held-out designs and laws (`HELD_DESIGNS`, `HELD_LAWS`); the number of constants of each law is `law.recovery_constants`; the random laws: `phase12/laws.json` | §8.1, §12.8, §12.11 |
| Table S19 (error of the selected function, `tab:conf-error`) and the text of Section S6.2 | written by `phase12_tables.py` from `phase12/arms.jsonl`; `phase12/summary.md` §5, where the laws of the menu are split by design and not by instrument strength | §12.11 |
| Section S6.2, the paragraph "Symbolic regression without instruments": a summary of Section S7.2 and Table S22, below | `phase13_plainsr.py` → `phase13/plainsr.md` | §12.12 |
| Table S20 (the verdict against the truth, `tab:conf-verdict`) and the text of Section S6.3 | written by `phase12_tables.py` from `phase12/arms.jsonl`; `phase12/summary.md` §7 for every column except "within 0.2 sd"; `phase12/facts.json` for the verdicts by design | §12.11 |
| Section S6.3, the paragraph "Three recomputations of the verdict": summaries of Sections S7.4 (no trimming), S7.5 (the whole accepted set) and S7.6 (without the guards), below | `phase13/untrimmed.md` §1 and §3; `phase13/fullset.md` §1; `phase13/conditions.md` §4; the numbers are copied into the source (`paper/sections/confirmatory.tex`) by hand | §12.12 |
| Table S21 (recovery by candidate set, `tab:conf-recovery`) and the text of Section S6.4 | written by `phase12_tables.py` from `phase12/arms.jsonl`; the same counts are in `phase12/summary.md` §2 ("By group") and §3; the paired tests in §2; the menu with a test in §6; the median number of candidates in §8; the rule and its outcome: `phase12/DECISION.md` | §12.11 |
| Section S6.4, the paragraph "The report with the larger candidate set": a summary of Section S7.10 | `phase13_poolreport.py --report` → `phase13/poolreport.md`; the method's median of 19 candidates: `phase12/summary.md` §8 | §12.12, §12.11 |
| Section S6.5 (`sec:conf-further`), the paragraph "Intervals": a summary of Section S7.12 and Table S26, below | `phase12/inference.md`; `phase12/oracle.md` | §12.11 |
| Section S6.5, the paragraph "Bands": a summary of the two bands for the function, whose section and tables are Section S8 and Tables S27 and S28, below | `phase13/band.md` and `phase13/formulaband.md`; the numbers are copied into the source (`paper/sections/confirmatory.tex`) by hand | §12.12 |
| Section S6.5, the paragraph "Repetitions of the search": a summary of Section S7.13, below, with the four searches pooled in its last sentence | `phase13_reruns.py --report` → `phase13/reruns.md`; `phase13_union.py --report` → `phase13/union.md` | §12.12 |
| Section S7.1 (`sec:supp-first-scope`: what the design of the first evaluation does not cover) | a list, no computation | |
| Table S22 (the squared-error search with its own pick, `tab:conf-plainsr`) and Section S7.2 (`sec:supp-first-plainsr`) | `phase13_plainsr.py` → `phase13/plainsr.md`, from `phase12/runs.jsonl` and `phase12/arms.jsonl`; the rows are copied into the record supplement's source (`paper/sections/supp-first.tex`) by hand | §12.12 |
| Section S7.3 (`sec:supp-first-bylaw`: the positive verdict by law, and the event that the proposition bounds) | by law and with one law left out: `phase13_conditions.py --report` → `phase13/conditions.md` §5; the event of the guarantee: `phase13/fullset.md` §2 | §12.12 |
| Section S7.4 (`sec:supp-first-untrimmed`: the verdict without trimming) | `phase13_untrimmed.py --report` → `phase13/untrimmed.md` §1, §3 and §4 | §12.12 |
| Section S7.5 (`sec:supp-first-fullset`: the verdict over the whole accepted set) and Table S23 (the verdict at other thresholds, `tab:conf-threshold`) | `phase13_fullset.py --report` → `phase13/fullset.md` §1 and §2b (the table), from `phase13/fullset.jsonl`; the rows are copied into the record supplement's source by hand | §12.12 |
| Section S7.6 (`sec:supp-first-guards`: the report without the guards of the S statistic) | `phase13/conditions.md` §4 (both guards removed, from `phase13/unguarded.jsonl`); each guard removed alone on twelve runs: `phase13_guards.py` → `phase13/guards.md` | §12.12 |
| Section S7.7 (`sec:supp-first-fstat`: the report and the first-stage F) | counts over the rows of `phase12/arms.jsonl` (the verdict, the first-stage F and the error of each run); they are not in `phase12/summary.md`; `phase12/facts.json`, written by `phase12_tables.py`, has the verdicts by design | §12.11 |
| Section S7.8 (`sec:supp-first-decomp`) and Table S24 (the three outcomes kept apart, `tab:conf-decomp`) | `phase13_decomp.py` → `phase13/decomp.md`, from `phase12/arms.jsonl`; the rows are copied into the record supplement's source by hand | §12.12 |
| Section S7.9 (`sec:supp-first-distilled`: what the distilled front adds) | `phase12/summary.md` §2 (recovery on the random laws by law and by design, for the method and the pool) and §4 (coverage) | §12.11 |
| Section S7.10 (`sec:supp-first-poolreport`: the report with the larger candidate set) | `phase13_poolreport.py --report` → `phase13/poolreport.md`; the method's median of 19 candidates: `phase12/summary.md` §8 | §12.12, §12.11 |
| Section S7.11 (`sec:supp-first-laws`) and Table S25 (by law, `tab:conf-laws`) | written by `phase12_tables.py` from `phase12/arms.jsonl`; `phase12/summary.md` §2 ("Fresh runs by law and design", "Held-out laws", "Random laws by law"), §4 (coverage) and §5 (errors by law) hold the same counts by design, which the table pools | §12.11 |
| Section S7.12 (`sec:conf-inference`) and Table S26 (inference on an independent sample, `tab:conf-inference`) | written by `phase12_tables.py` from `phase12/inference.jsonl`; `phase12/inference.md`; the coverage for the law's own form: `phase12/oracle.md` | §12.11 |
| Section S7.13 (`sec:conf-reruns`: repetitions of the search) | `phase13_reruns.py --report` → `phase13/reruns.md`; the earlier measurements it quotes: `phase11/rerun.md` and `phase11/oj.md` §1; the four searches pooled, in its last paragraph: `phase13_union.py --report` → `phase13/union.md` | §12.12, §12.10 |
| Section S8 ("Two bands for the function in the first evaluation", `sec:conf-band`, `paper/sections/supp-bands.tex`) and Table S27 (a sup-t band around the sieve 2SLS curve, `tab:conf-band`). Section S6.5 has a summary | `phase13_band.py --report` → `phase13/band.md`, from `phase13/band.jsonl`, `band_Jplus2.jsonl` and `band_J10.jsonl`; the rows are copied into the record supplement's source by hand | §12.12 |
| Table S28 (a band from the formula confidence set, `tab:conf-formulaband`) and the text on it in Section S8 | `phase13_formulaband.py --report` → `phase13/formulaband.md`, from `phase13/formulaband.jsonl`; the rows are copied into the record supplement's source by hand | §12.12 |
| Section S9, the second evaluation (`paper/sections/second.tex`, `sec:second`): Table S29 (its laws outside the class, `tab:second-laws`) ← `phase14_tables.py` → `paper/sections/second-laws.tex`, from `phase14/laws.json`; Table S30 (the primary outcomes, `tab:second-results`) ← `phase14_tables.py` → `paper/sections/second-results.tex`, from `phase14/analysis.jsonl`. The tables of the secondary outcomes and of the thirty new laws inside the class are Tables S31 and S32, and the table that lists those thirty laws is Table S95 | `phase14.py --part report` → `phase14/summary.md` | §12.13 |
| Section S10.1 (`sec:second-secondary`) and Table S31 (the secondary outcomes of the second evaluation, `tab:second-secondary`) | written by `phase14_tables.py` → `paper/sections/second-secondary.tex`, from `phase14/analysis.jsonl`; the same counts are in `phase14/summary.md` | §12.13 |
| Section S10.2 (`sec:supp-second-new`) and Table S32 (the outcomes of the thirty new random laws, `tab:second-new`) | written by `phase14_tables.py` → `paper/sections/second-new.tex`, from `phase14/analysis.jsonl`; the same counts are in `phase14/summary.md` | §12.13 |
| Sections S11.1 to S11.3, the third evaluation (`paper/sections/third.tex`, `sec:third`, whose section is titled "Third and fourth evaluations: the report with a reduced-form check"): Table S33 (the report alone and the amended verdict, `tab:third-results`) ← `phase15_tables.py` → `paper/sections/third-results.tex`, from `phase15/analysis.jsonl`; the first block heading of the table is in `third.tex`. The table of its laws is Table S96 | `phase15.py --part report` → `phase15/summary.md` §1, §2 and §4 for the table; §3 for the comparison with the sieve in the text | §12.14 |
| Section S11.1 (`sec:third-check`), the paragraph "Where the rule comes from": the counts of the exploration on the runs of the first two evaluations | `phase15_exploration.py` → `phase15/exploration.md`, from `phase15/exploration.jsonl`; the numbers are copied into the source by hand | §12.14 |
| Section S11.4, the fourth evaluation (`sec:fourth`, in `third.tex`): Table S34 (the report alone and the amended verdict by cell, with the median first-stage F and the runs in which the method is closer than the sieve, `tab:fourth-results`) ← `phase16_tables.py` → `paper/sections/fourth-results.tex`, from `phase16/analysis.jsonl`; the header and the first block heading of the table are in `third.tex` | `phase16.py --part report` → `phase16/summary.md` §1 and §2 for the table and the text; §3 for the first-stage F and the comparison with the sieve. Not in the summary, and computed from `phase16/analysis.jsonl` without a committed script: the errors and deviations of the three wrong verdicts that remain, the exact interval for 50 of 53, the count of the power law among the verdicts kept under the heteroskedastic error, and the paragraph "The threshold" (the amended verdict at 0.05, 0.15 and 0.20); the numbers of the text are copied into the source by hand | §12.15 |
| Section S11.5 ("What the two evaluations establish", `sec:third-summary`): the third and the fourth evaluation together (148 of 154), and the positive verdicts of the report alone in the second, third and fourth | sums of `phase15/summary.md` §1 and `phase16/summary.md` §1 (98 of 101 and 50 of 53), made after both were read; the shares of the report alone from those two files and `phase14/summary.md`; no script prints the sums | §12.13, §12.14, §12.15 |
| Section S12, the fifth evaluation (`sec:fifth`, `paper/sections/fifth.tex`; its subsections, Sections S12.1 to S12.6, are `sec:fifth-design`, `sec:fifth-results`, `sec:fifth-baselines`, `sec:fifth-sets`, `sec:fifth-size` and `sec:fifth-summary`): Table S35 (`tab:fifth-results`: the report alone and the amended verdict by cell, laws outside the class and textbook laws) ← `phase17_tables.py` → `paper/sections/fifth-results.tex`; Table S36 (`tab:fifth-verdicts`: the verdicts against the errors, all cells and by whether the condition holds) ← `fifth-verdicts.tex`; Table S37 (`tab:fifth-baselines`: the formula against the four baselines) ← `fifth-baselines.tex`; all three from `phase17/analysis.jsonl`. The headers and the first block headings of the tables are in `fifth.tex`. The table of its laws and the table by law are Tables S97 and S39, below | `phase17.py --part report` → `phase17/summary.md` §1 to §3 and §5 for Tables S35 and S36 (the table sums the cells of §2 into "condition holds" and "condition fails"), §6 for Table S37, §4 for the paragraph "The stricter verdict", §7 and §8 for Section S12.4 (`sec:fifth-sets`). Not in the summary, and computed from `phase17/analysis.jsonl` without a committed script: the paragraph "Where the wrong verdicts are" (the errors of the 46 wrong verdicts, the 21 on one law and the formula selected there, the count without that law, the two intervals for P1), the paragraph "The threshold", the three wrong verdicts on the kink law, the runs in which each estimate is within 0.2 (the column "Baseline within 0.2" of the table is written by `phase17_tables.py`), and the percentiles of the run-by-run differences from the sieves; the numbers of the text are copied into the source by hand | §12.16 |
| Table S38 (rejection of the true form by the statistic of the report, by design, `tab:fifth-size`) and the paragraph "Size" of Section S12.5 (`sec:fifth-size`) | `phase17_tables.py` → `paper/sections/fifth-size.tex`, which sets the first table of `phase17/size.md` (← `phase17_size.py --part report`, from `phase17/size.jsonl`) in LaTeX | §12.16 |
| Section S12.5, the paragraph "Three tuning constants": a summary of Section S13.3 (`sec:supp-fifth-sens`) and of its Table S40 (`tab:fifth-sens`), below | `phase17/sensitivity.md`; the numbers are copied into the source by hand | §12.16 |
| Section S12.6 ("What the fifth evaluation changes", `sec:fifth-summary`): 148 of 154 on the twelve laws of the third and fourth evaluations beside 301 of 347 and 72% by law on the thirty-two new ones | `phase17/summary.md` §1; the sum of `phase15/summary.md` §1 and `phase16/summary.md` §1, made after both were read | §12.14, §12.15, §12.16 |
| Section S13 ("Further results of the fifth evaluation", `sec:supp-fifth`, `paper/sections/supp-fifth.tex`): Table S39 (`tab:fifth-bylaw`: each of the thirty-two laws in its 35 runs, with the median errors of the formula, of the two sieves and of the control-function regression) in Section S13.1 (`sec:supp-fifth-bylaw`); the candidate sets and the second search in Section S13.2 (`sec:supp-fifth-sets`); Table S40 (`tab:fifth-sens`: one tuning constant changed at a time) in Section S13.3 (`sec:supp-fifth-sens`) | `phase17_tables.py` → `paper/sections/fifth-bylaw.tex`, from `phase17/analysis.jsonl` (the counts by law are those of `phase17/summary.md` §3; the medians by law are computed by the script), and → `paper/sections/fifth-sens.tex`, which sets the table of `phase17/sensitivity.md` in LaTeX; the text of Section S13.2 from `phase17/summary.md` §7 and §8; the selected formula on `p17_bump_7` (a multiple of log x in 17 of its 21 amended runs) is read from `analysis.jsonl` without a committed script | §12.16 |
| Section S14 ("A re-analysis of the records of the five evaluations", `sec:supp-reanalysis`, `paper/sections/supp-reanalysis.tex`): Table S41 (`tab:re-templates`: the templates alone against the method) in Section S14.1; Table S42 (`tab:re-bylaw`: the verdict by law) in Section S14.2; Table S43 (`tab:re-selective`: the verdict as a selective procedure) in Section S14.3; Table S44 (`tab:re-hybrid`: fallback rules) in Section S14.4 | `phase21_reanalysis.py --part report` → `phase21/summary.md` §3 for Table S41, §1.3 and §2 with `phase21/bylaw.md` for Table S42, §1 for Table S43, §4 for Table S44; the rows are copied into the source by hand | §12.20 |
| Section S14.5 (`sec:supp-re-stable`: the five evaluations with the stable check) | `phase22_checks/stable.md`, the sections `p15`, `p16`, `p17`, `explore`, `sens` and `p21b` | §12.21 |
| Section S14.6 (`sec:supp-re-chronology`) and Table S45 (what each evaluation fixed, `tab:re-chronology`) | `phase21_chronology.py` → `phase21/chronology.md` §1 and §2. Its §3 to §5 classify the numbers of the abstract and of the introduction as they were when the script was run; the record supplement does not print them (§8) | §12.20 |
| Section S15 ("The sixth evaluation in full", `sec:sixth-full`, `paper/sections/supp-sixth-full.tex`; its subsections, Sections S15.1 to S15.7, are `sec:sixth-design`, `sec:sixth-primary`, `sec:sixth-baselines`, `sec:sixth-verdict`, `sec:sixth-secondary`, `sec:sixth-seeds` and `sec:sixth-summary`): Table S46 (`tab:sixth-errors`: the error of the final procedure, of the other candidate sets, of the fallback rule and of the baselines), in Section S15.3 | `phase18.py --part report` → `phase18/summary.md` §1.1 and §1.2 (the errors and the paired comparisons), §4 (the hybrids) and §5 (the baselines); the rows are copied into the source by hand | §12.17 |
| Table S47 (`tab:sixth-verdict`: the amended verdict of the final procedure against the errors), in Section S15.4 | `phase18/summary.md` §3.1 to §3.3; the scoring of P2 in `phase18/expectations.md`; the rows are copied into the source by hand | §12.17 |
| Section S15.2 (the three primary expectations) and Section S15.5 (the secondary ones) | `phase18_expectations.py --part report` → `phase18/expectations.md`, the sections "Verdicts", "P1" to "P3" and "S1" to "S12"; Table S48 lists all fifteen | §12.17 |
| Section S15.6 (the outcomes by seed; the draws that the laws of a seed share) and Section S15.7 (what the sixth evaluation changes) | `phase18_byseed.py` → `phase18/byseed.md`; for Section S15.7, the sources of Sections S15.2 to S15.6 | §12.17 |
| Section S16 ("Further results of the sixth evaluation", `sec:supp-sixth`, `paper/sections/supp-sixth.tex`): Table S48 (`tab:sixth-expect`: the fifteen expectations and their outcomes) in Section S16.1 | `phase18_expectations.py --part report` → `phase18/expectations.md`; the rows are copied into the source by hand, as those of every table of this section | §12.17 |
| Table S49 (`tab:sixth-groups`: errors by group of laws) in Section S16.2; Table S50 (`tab:sixth-attribution`: what each source of candidates adds) in Section S16.3 | `phase18/summary.md` §1.1 for Table S49; §1.1 to §1.5 and §2 for Table S50 | §12.17 |
| Table S51 (`tab:sixth-bylaw`: each law) in Section S16.4; Table S52 (`tab:sixth-guards`: the report with and without the guards) in Section S16.5 | `phase18/summary.md` §1.6 and §3.2 for Table S51; §3.4 for Table S52 | §12.17 |
| Section S16.6 (`sec:supp-sixth-units`: the units arm); Table S53 (`tab:sixth-jacobian`: Jacobian diagnostics) in Section S16.7 | `phase18/summary.md` §6; §7, and the section "Jacobian diagnostics and the flag of weak identification" of `phase18/expectations.md` | §12.17 |
| Table S54 (`tab:sixth-seeds`: the primary outcomes by seed and the distinct draws of each evaluation) in Section S16.8 | `phase18_byseed.py` → `phase18/byseed.md` | §12.17 |
| Section S16.9 (`sec:supp-sixth-stable`: the sixth evaluation with the stable check); Section S16.10 (`sec:supp-sixth-records`: failures, times and the records) | `phase18/expectations.md`, the sections "Sensitivity to the stable version of the reduced-form check" and "Things a reader should know"; `phase18/summary.md` §8 | §12.17, §12.21 |
| Table S55 (`tab:sixth-laws`: the thirty-two laws of the sixth evaluation) in Section S16.11 | `phase18/laws.json` and `phase18/summary.md` §9; set by hand, with no script as `phase17_tables.py` has for the laws of the fifth | §12.17 |
| Section S17 ("A replication of the sixth evaluation with independent draws", `sec:supp-sixth-replication`, in `paper/sections/supp-sixth.tex`), its design in Section S17.1 (`sec:supp-rep-design`) with the check of the draws | the docstring of `phase24.py`; `phase24.py --part check` → `phase24/draws_check.md` | §12.22 |
| Table S56 (`tab:sixth-rep-expect`: the six expectations and the dispersion, quoted, with the numbers of the replication and of the sixth evaluation on the same three cells) in Section S17.2 (`sec:supp-rep-expect`) | `phase24.py --part expectations` → `phase24/expectations.md`; the column of the sixth evaluation from `phase24.py --part known` (printed, and quoted in the docstring); the paragraphs after the table from the tables of `expectations.md` and from `phase24/summary.md` §3 (by law), §5 (the true form inside the class) and §7 (by seed index); the rows are copied into the source by hand, as those of every table of this section | §12.22 |
| Table S57 (`tab:sixth-rep-groups`: median errors and runs within 0.2 by cell and by family) and Table S58 (`tab:sixth-rep-paired`: every estimate against the final procedure, in the sample and for the derivative) in Section S17.3 (`sec:supp-rep-errors`) | `phase24/summary.md` §1 for Table S57; §2.1 and §2.3 for Table S58, with the fresh sample of the text from §2.2 | §12.22 |
| Section S17.4 (`sec:supp-rep-verdict`: the verdict and the fallback rule) | `phase24/summary.md` §4 (the verdict by class, cell and family, and the withheld verdicts), §3 (the wrong verdicts by law) and §1 and §2.5 (the fallback rule); for the stable check, `expectations.md`, R2 to R4 | §12.22 |
| Table S59 (`tab:sixth-rep-elasticity`: the error of the elasticity at the median of x and at the three quartiles pooled, with the points where it is defined) in Section S17.5 (`sec:supp-rep-elasticity`) | `phase24/summary.md` §6 | §12.22 |
| Table S60 (`tab:sixth-rep-seeds`: the outcomes by seed index) in Section S17.6 (`sec:supp-rep-seeds`) | `phase24/summary.md` §7; the dispersion from `expectations.md`, R7 | §12.22 |
| Section S17.7 (`sec:supp-rep-records`: failures, values that are not finite, and times) | `phase24/summary.md` §8; the wall times from the logs of the run (§3.3) | §12.22 |
| Table S61 (recovery on the main grid, `tab:final-main`) and the text of Section S18.2 | `phase9/summary.md` §1, and the bullet "Median error of the method's pick" in §4; the intervals in Tables S61 to S63: `phase11/arms.md` §2 | §12.8, §12.10 |
| Table S62 (instrument strength, `tab:final-ladder`) | `phase9/summary.md` §2 | §12.8 |
| Table S63 (held-out laws and designs, `tab:final-heldout`) | `phase9/summary.md` §3 | §12.8 |
| Table S64 (the report by the outcome of the run, `tab:ident`) and the paragraphs after it | `phase9/summary.md` §4: the table "The report by the outcome of the run", the bullets after it and the table "False alarms". The comparison without the templates (7%, 18 of 258, seven weak-instrument runs reported as identified) is `phase5/summary.md` §3 | §12.8, §12.4 |
| Table S65 (the formula by the verdict, `tab:final-verdict`) | `phase9/summary.md` §4, first two tables | §12.8 |
| Table S66 (the experiments of Section S19, `tab:experiments`) | a list; run counts as in §3.3 above | |
| Table S67 (plain SR against the one-step search, under both rules, `tab:phase2`) and the text of Section S19.1 | `phase11_rerun_report.py` → `phase11/rerun.md` §1 and §2 (per-cell tables, "Symbolic IV outcomes"); the counts of the first run and the seeds that differ: §4; the sensitivity to K and C, from the first run: `phase2/summary.md` | §12.10, §12.1 |
| Table S68 (baselines, under both rules, `tab:phase3`) and the text of Section S19.2 | `phase11_rerun_report.py` → `phase11/rerun.md` §1 and §3 ("Headline" and per-cell tables); the paired counts between generators and between rules, and the median time of a distilled search, are in §5 of that file; the first run: `phase3/summary.md` | §12.10, §12.2 |
| Table S69 (the four fronts pooled, `tab:breadth`), Table S70 (rules by candidate sets, `tab:rules`) | `phase4/summary.md` §1, §2 and §3 | §12.3 |
| Figure S3 (recovery against sample size, `fig:nscale`), Figure S4 (separation margin, `fig:separation`) | `phase4_report.py` → `phase4/fig_nscale_light.png`, `phase4/fig_separation_light.png`; `phase4/summary.md` §4 and §7 | §12.3 |
| Table S71 (five selection statistics, `tab:statistic`) and the measured event, Section S19.4 | `phase8/summary.md`, `phase8/hetero.md`, `phase8/sandwich.md` | §12.7 |
| Table S72 (demand and labour-supply shapes, `tab:environments`), Section S19.5 | `phase6/summary.md` | §12.5 |
| Table S73 (search budget and templates, `tab:budget`), Section S19.6 | `phase7/budget.md` | §12.6 |
| Table S74 (inference after selection, `tab:inference`), Section S19.7 | `phase5/summary.md` §1 | §12.4 |
| Section S19.8 and Table S98 (selection on a separate sample, `tab:split`) | `phase5/summary.md` §2 | §12.4 |
| Section S19.9 (a four-point instrument) | `phase5/discrete.md` | THEORY §5 |
| Section S19.10 and Table S75 (candidate sets under the final rule, `tab:arms`) | `phase11/arms.md` §1; the fourth comparison (a menu with a specification test): §3 | §12.10 |
| Table S76 (Engel curves, FES, with the pooled candidates, `tab:engel`), Section S20.1 | `phase6/engel.md`, `engel_synthetic.md` | §12.5 |
| Section S20.1, the paragraph on the candidates of the method | `phase12/apps.md` §1 | §12.11 |
| Table S77 (Engel curves, ENIGH, with the pooled candidates, `tab:enigh`) | `phase10/enigh.md` | §12.9 |
| Table S78 (Engel curves, ENIGH, with the candidates of the method, `tab:enigh-method`) and the method's food-at-home formula in Section S20.2 | `phase12/apps.md` §2: the table of the 24 runs (selection, source, verdict and distance, of which the record supplement prints the full-sample formula and the three verdicts and distances per share) and "Food at home, all households: the new selection in full" | §12.11 |
| Figure S5 (the share of food at home on ENIGH, `fig:enigh`) and the paragraph on it | `phase11_checks.py --part figure` → `paper/figures/enigh_food.pdf`; the values of the curves: `phase11/checks.md` §1 | §12.10, §12.11 |
| Section S20.2, the hold-out paragraph | `phase10/enigh_holdout.md` (the selections and the uncorrected statistics), `phase11/checks.md` §3 (the corrected ones); which first-half selections are also the method's: `phase12/apps.md` §2, "Hold-out check" | §12.9, §12.10, §12.11 |
| Section S20.2, the paragraph on the critical value, the optimizer and the penalty | `phase11/checks.md` §2, §5 and §4 | §12.10 |
| Table S79 (food at home across instrument sets and household sizes, `tab:enigh-bases`) | `phase12/enigh_bases.md` | §12.11 |
| Section S20.3 and Table S80 (the simulation calibrated to the survey, `tab:enigh-sim`) | `phase11/calibrated.md`; with the candidates of the method: `phase12/apps.md` §5 | §12.10, §12.11 |
| Section S20.4 (`sec:enigh-use`: functionals of the food-at-home curve): Table S81 (the share and the elasticity at median expenditure by sample and weighting, `tab:enigh-use`) | `phase17_tables.py` → `paper/sections/fifth-enigh.tex`, from the tables of `phase17/enigh_use.md` (← `phase17_enigh.py --part report`, from `phase17/enigh_use.json`); the file is read by `supp-applications.tex` | §12.16 |
| Table S82 (the four summaries of uncertainty by cell, `tab:enigh-unc-cells`), in Section S20.4 | `phase20_uncertainty.py --part report` → `phase20/uncertainty.md`; the rows are copied into the source by hand | §12.19 |
| Section S20.5 (`sec:enigh-robust`: robustness of the food-at-home application), the paragraph "Five searches" and Table S83 (the forms of the pooled set with the range of each functional, `tab:enigh-pooled-set`) | `phase20/stability.md`; `phase20/uncertainty.md`, "The pooled five-search set: summaries (b) and (c)" | §12.19 |
| Section S20.5, the paragraph "A bounded violation of the exclusion restriction" and Table S84 (`tab:enigh-excl`) | `phase20_exclusion.py --part report` → `phase20/exclusion.md` | §12.19 |
| Section S20.5, the paragraph "Survey weights and the design" and Table S85 (`tab:enigh-weighted`) | `phase20_weighted.py --part report` → `phase20/weighted.md` | §12.19 |
| Section S20.5, the paragraph "The reduced-form check" | `phase15/enigh_check.md`; with the stable version, `phase22_checks/stable.md`, the sections `app15`, `app17`, `appw`, `appx` and `apps` | §12.14, §12.21 |
| Section S20.6 (`sec:apps-domain`: the domain of the reported formulas) and Table S86 (`tab:domain`) | `phase20_domain.py --part report` → `phase20/domain.md` | §12.19 |
| Section S20.7 (`sec:apps-two-supp`: Engel curves with two regressors, the design and the results that the record's Section 9.4 summarizes) and Table S87 (`tab:enigh2-P`: the method on all households: for each share the selected formula with its source, p, S, the verdict, the candidates, the forms not rejected with the distinct functions among them, the farthest form not rejected, and the constants at the bound) | `phase28_tables.py` → `paper/tables/supp_enigh2_P.tex`, from `phase28/runs.jsonl`; the same numbers in `phase28/summary.md` §0 and §1, with the AR intervals of the text; the Wald standard error of the floor from `sets.P.se` and the S statistics of the templates from `sets.P.checks` of the whole-sample rows of `runs.jsonl` (§6); the two smoke tests of the design paragraph from `phase28/smoke/runs.jsonl` and `phase28/smoke2/runs.jsonl` | §12.25 |
| Table S88 (`tab:enigh2-food`: food at home: the 18 distinct functions among the 38 forms not rejected, in increasing order of S, each at its S minimizer, with the share, the elasticity and the household-size effect at the median household) and the paragraph after it | `phase28_tables.py` → `paper/tables/supp_enigh2_food.tex`, from `phase28/runs.jsonl` and `analysis.jsonl`; the list of the 38 forms in `phase28/summary.md` §1, the bound in its "Details" | §12.25 |
| Table S89 (`tab:enigh2-elast`: the expenditure elasticity at fixed household size, by estimator) and Table S90 (`tab:enigh2-size`: the effect of household size at fixed per-capita expenditure, in points of the share), each at the median household and averaged over the interior, and the paragraph after them | `phase28_tables.py` → `paper/tables/supp_enigh2_elasticity.tex` and `supp_enigh2_d_logsize.tex`, from `phase28/analysis.jsonl`; the same numbers in `phase28/summary.md` §2 and §3 | §12.25 |
| Figure S7 (`fig:enigh2-food`: food at home: the elasticity and the household-size effect against per-capita expenditure for households of two, four and six, for the selected formula, the 18 distinct functions among the forms not rejected and the rejected Working–Leser form; not fixed in advance) and the paragraph "Away from the median household" | `phase28_figure.py` → `paper/figures/enigh2_food.pdf` (copy: `phase28/enigh2_food.png`); what is drawn, with the range over the forms at the 5th percentile, the median and the 95th percentile of per-capita expenditure for each household size: `phase28/figure.json`. The counts of households in the two corners that the paragraph names (147 couples among the tenth of households with the lowest per-capita expenditure, 22 households of six among the tenth with the highest) are not in `figure.json`; they are counts on `data/enigh2022.csv`, with the sample of `phase10_enigh.py` | §12.25 |
| Table S91 (`tab:enigh2-holdout`: the hold-out: each estimator fitted on one half of the sampling units and tested on the other, both directions) and the paragraphs "The hold-out" and "Compute" | `phase28_tables.py` → `paper/tables/supp_enigh2_holdout.tex`, from the hold-out rows of `phase28/analysis.jsonl`; `phase28/summary.md` §4 and, for the half selections, §0 and the half rows of `runs.jsonl`; the times from `phase28/summary.md` §5 and the logs of the run (§3.3) | §12.25 |
| Table S92 (orange juice under five covariances of the moments, `tab:oj-hac`), in Section S20.8 | `phase20_oj.py --part report` → `phase20/oj.md` | §12.19 |
| Section S20.8 (orange juice) | `phase10/summary.md`; the sentence on χ²(K − p): `phase11/checks.md` §2; the sentences on the second run and on the logarithm of the number of weeks: `phase11/oj.md` §1 and §2; the sentence on the candidates of the method: `phase12/apps.md` §3 | §12.9, §12.10, §12.11 |
| Section S20.9 (Angrist–Krueger) | `phase6/ak.md`; the second run, with the candidates of the method: `phase12/ak_method.md` (and `phase12/apps.md` §4 for what the saved selection alone determines) | §12.5, §12.11 |
| Section S20.9, the rank safeguard on the Angrist–Krueger report | `phase20/rank.md`, "Schooling (Angrist–Krueger), candidates of the method" | §12.19 |
| Section S20.10 ("Further results of the applications of the paper", `sec:apps-further`): Table S93 (food at home: five searches and the pooled set, `tab:enigh-searches`) and Table S94 (the share and the elasticity at median expenditure with four summaries of their uncertainty, `tab:enigh-unc`) | `phase20_stability.py --part report` → `phase20/stability.md`; `phase20_uncertainty.py --part report` → `phase20/uncertainty.md`, with the functionals by sample and weighting from `phase17/enigh_use.md`; the rows are copied into the source by hand | §12.19, §12.16 |
| Figure S6 (the food-at-home curve with the forms of the pooled set and the alternative estimates, `fig:enigh-forms`), in Section S20.5 | `phase20_figure.py --part figure` → `paper/figures/enigh_food_forms.pdf` (copy: `phase20/enigh_food_forms.png`); what is drawn: `phase20/figure.json` and `phase20/figure.md` | §12.19 |
| Table S95 (the thirty new random laws of the second evaluation, `tab:second-newlaws`), the first table of Section S21 ("Additional tables", `app:tables`) | written by `phase14_tables.py` → `paper/sections/second-newlaws.tex`, from `phase14/laws.json` | §12.13 |
| Table S96 (the twelve laws outside the class of the third evaluation, `tab:third-laws`). The fourth evaluation uses the same laws and has no table of laws | written by `phase15_tables.py` → `paper/sections/third-laws.tex`, from `phase15/laws.json` | §12.14 |
| Table S97 (the thirty-two laws outside the class of the fifth evaluation, `tab:fifth-laws`) | written by `phase17_tables.py` → `paper/sections/fifth-laws.tex`, from `phase17/laws.json` | §12.16 |
| Table S99 (two values of τ, `tab:tau`) | `phase5/summary.md` §3 | §12.4 |
| Table S100 (compute, `tab:compute`) and the paragraph after it | §3.3 above; the table has the steps of Phases 2 to 12 and, in its last fourteen rows, the two steps of Phase 21, the stable check of Phase 22, three steps of Phase 19, Phase 18, Phase 24, Phase 28 (the row "Engel curves with two regressors": 14.4 h with one worker, and 9 min for the baselines, the functionals and the hold-out), Phases 26 and 27 (74.4 h and 41 min; 11.2 h and 8 min), Phase 30 (the row "Test of the distance rule on new samples": 792 samples, 2,376 searches, 21.8 h with 3 workers), Phase 31 (the row "Test of the distance rule on new heteroskedastic samples": 216 samples, 648 searches, 8.7 h with 3 workers) and Phase 34 (the last row, "Test of the extended first step": 3,240 and 648 samples, 1,944 searches, 8 min and 25.0 h with 3 workers); the paragraph after it gives the times of Phases 13 to 17, which §3.3 has by step. Phases 20, 29, 32, 33, 35 and 36 are not in the table | |
| Table S101 (`tab:supp-strength`: the strength of the instruments of the simulations in conventional units) and the paragraph before it (`paper/sections/appendix-tables.tex`) | `phase36_strength_table.py` → `paper/tables/supp_strength.tex`, from the 19 rows by level, d and n of `phase36/strength/cells.jsonl`; the paragraph is set by hand from `phase36/strength/strength.md` §1. The column nπ² prints 62 and 22 for 62.5 and 22.5 | §12.33 |

The numbers are those of `paper/record.aux` and `paper/record-supplement.aux` after the build of 72 and 176 pages (the
`\newlabel` lines of the two files give the printed number of every label). `phase11/arms.md` calls the
record supplement's Section S18 "Section 5" in a heading, as it was numbered when the file was written, and
`phase12_tables.py` and the files of Phase 12 say "confirmatory evaluation" for what the record supplement's Section S6
titles "Evaluation" and the record calls the first evaluation. `phase21/chronology.md` and the comments of the
scripts of Phases 12 to 17 name sections and tables of the record by the numbers of the build of 69 and 73 pages;
the second of the two tables of conversion above converts them.

Verified against the two `.aux` files for this build: every printed number in the tables of the record and the
record supplement above, and every row of the second table of §6.2 (its last row against the text of `paper/sections/theory.tex`, the assumption having no
label); no row of that table changed with this build. The numbers of the tables of the paper and its supplement
were read from `paper/main.aux` and `paper/supplement.aux` of the build of 35 and 113 pages.

### 6.2 Numbering of the results

The paper has four results: the theorem is stated in its Section 2.5 (`sec:cf-theory`, `paper/sections/cf-procedure.tex`), the
assumptions, the lemma, the proposition and the corollary in Section S13 of its supplement (`sec:supp-theory`,
`paper/sections/cf-supp-theory.tex`), and all are proved in Section S15 (`app:cf-proofs`, `paper/sections/cf-supp-proofs.tex`):

| Label in the source | Printed number | Lean |
|---|---|---|
| `res:LemmaCFid` | Lemma S1 | not machine-checked; no entry in THEORY.md |
| `res:PropositionCF` | Proposition S1 | not machine-checked; no entry in THEORY.md |
| `res:TheoremCF` | Theorem 1 | not machine-checked; no entry in THEORY.md |
| `res:CorollaryCF` | Corollary S1 | not machine-checked; no entry in THEORY.md |

THEORY.md and the Lean files under `lean/` are of the results of the record, and so is the rest of this section.

The record and the record supplement number their results in order of appearance, one counter per kind and per
document, with an S before the numbers of the record supplement. THEORY.md, the Lean files under `lean/` and the
comments in the code keep the earlier names, in which a result is numbered after the theorem it belongs to. In the
source each statement carries the label `res:<earlier name>`, so the correspondence below is read from
`paper/record.aux` and `paper/record-supplement.aux` after a build. Five results were added after THEORY.md and the formalization and have a
label in the same style but no entry in THEORY.md: `res:Proposition1.3`, `res:Corollary1.2`, `res:Lemma5`,
`res:PropositionNS` and `res:PropositionND`.

| THEORY.md and Lean (label in the source) | Printed number | Document | Lean |
|---|---|---|---|
| Lemma 1 | Lemma 1 | record | `Lemma1.lean` |
| Lemma 2 | Lemma 2 | record | not formalized: its proof applies cited theorems |
| Theorem 1 (i), (ii) | Theorem 1 | record | `Thm1.lean` |
| Corollary 1.1 | Corollary 1 | record | not formalized: its proof applies cited theorems |
| Corollary 1.2 (derivatives and elasticities; label `res:Corollary1.2`, no entry in THEORY.md) | Corollary 2 | record | not formalized: its proof applies Corollary 1.1 and the mean value theorem |
| Proposition 1.3 (the pilot-weight statistic; new) | Proposition 1 | record | its deterministic steps are in `PilotWeight.lean`; the probabilistic ones are not formalized |
| Theorem 1 (iii) | Theorem S1 | record supplement | `Thm1iiiSelected.lean` |
| Proposition NS (formulas with a switch; label `res:PropositionNS`, no entry in THEORY.md) | Proposition S1 | record supplement | no file in `lean/SymbolicIV/`; not machine-checked |
| Proposition 5 | Proposition 2 | record | `Prop33Prop5.lean` (the event logic and part (c)) |
| Proposition ND (near-duplicates; label `res:PropositionND`, no entry in THEORY.md) | Proposition S2 | record supplement | no file in `lean/SymbolicIV/`; not machine-checked |
| Lemma 5 (trimmed distances; new) | Lemma 3 | record | added after the formalization; not machine-checked |
| Proposition 1.2 | Proposition S3 | record supplement | added after the formalization; not machine-checked |
| Proposition 4 | Proposition S4 | record supplement | `Prop4.lean` |
| Theorem 3(a), Theorem 3(b) | Theorem S2, Theorem S3 | record supplement | `Thm3a.lean`, `Thm3b.lean` |
| Lemma 4 | Lemma S1 | record supplement | `Lemma4a.lean` for part (a); part (b) not formalized: its proof applies cited theorems |
| Proposition 3.3 | Proposition S5 | record supplement | `Prop33Prop5.lean` |
| Proposition 2.1 | Proposition S6 | record supplement | `Prop21.lean` |
| Theorem 2 | Theorem S4 | record supplement | `Thm2Assembly.lean`, `Thm2Conditioning.lean`, `TreeCount.lean` |
| Corollary 2.2, Corollary 2.3 | Corollary S1, Corollary S2 | record supplement | `Cor22.lean` (the algebra of Corollary 2.2) |
| Proposition 2.4 | Proposition S7 | record supplement | `Prop24.lean` |
| Corollary 2.5 | Corollary S3 | record supplement | `Lemma3Algebra.lean` (the sandwich) |
| Lemma 3 (concentration) | Lemma S2 | record supplement | `Lemma3Algebra.lean`, `Thm2Conditioning.lean` |
| Conjecture 4(c) | Conjecture S1 | record supplement | a conjecture; not proved |
| Assumption (A5) | Assumption (A4) | record | |

The last column names the file of `lean/SymbolicIV/` by its file name; `lean/REPORT.md` and
`lean/FORMALIZATION_PLAN.md` say what each file proves and are the reference for it. In the record, Lemma 3 is now
the lemma on trimmed distances; the concentration lemma that earlier versions printed as Lemma A.1 is Lemma S2 of
the record supplement. The proofs of the record's results are in its Appendix A, those of the record supplement's in
its Section S4,
except Theorem S1 and Propositions S1 and S2, which are proved where they are stated (Sections S1.4, S1.5 and
S1.10).

---

## 7. Inventory of the committed results

Record counts are lines of the JSONL files. `replication/checksums.sha256` has the SHA-256 of each of 337 committed files, 22 of them added for Phases 42, 44 and 45 as the end of this paragraph says; of the other 315, the 308
that `replication/clear_results.py` lists (`phase41/mc.jsonl.gz` among them, hashed as it is) and the seven records and
reports of Phase 40, which lie in subfolders (the list `EXTRA` of `verify_checksums.py`). The hashes are of the files with LF line endings, as git stores them: for
the text files (`*.jsonl`, `*.json`, `*.md`) every CRLF is read as LF before hashing, and the PNG figures are hashed
as they are. A copy of the repository is checked, on any system, by

```
python replication/verify_checksums.py
```

which reports every file that differs or is missing and exits with code 1 if there is one. It gives the same answer on
a clone on Windows, where git's default conversion (`core.autocrlf=true`) writes CRLF endings, on a clone on Linux or
macOS, and on a download of the repository archive; on a copy with LF endings `sha256sum -c
replication/checksums.sha256` agrees with it. Each hash equals the SHA-256 of the committed blob (`git show
HEAD:<file> | sha256sum`). The file is rewritten, after any result changes, from the repository root by

```
python replication/verify_checksums.py --write
```

`clear_results.py` lists every `*.jsonl`, `*.json`, `*.md` and `*.png` file directly under a folder
`experiments/phase*`, so the command covers the files of a new phase without change, and only the committed ones
(`git ls-files`) are kept, so that the records of a job that is still writing are left out. The
count of 315 is that of Phases 2 to 24 and 28 (129 for Phases 2 to 14, the 9 files of Phase 15, the 4 of Phase 16, the 11 of Phase 17, the 8 of Phase 18, the 7 of Phase 19, the 21 of Phase 20, the 5 of Phase 21, 6 of the folder `phase22_checks`, the 2 of Phase 23, the 6 of Phase 24 and the 5 of Phase 28), the 6 files of Phase 26 (`laws.json`, the laws of `experiments/phase26.py`, with `draws_check.md`, `runs.jsonl`, `analysis.jsonl`, `summary.md` and `expectations.md`) the 5 of Phase 27 (`draws_check.md`, `runs.jsonl`, `analysis.jsonl`, `summary.md` and `expectations.md`), the 2 of Phase 29 (`verify.jsonl` and `reports.jsonl`), the 7 of Phase 30 (`draws_check.md`, `runs.jsonl`, `analysis.jsonl`, `candidates.jsonl`, `summary.md`, `expectations.md` and `exploratory.md`) the 7 files of the same names of Phase 31, the 2 of Phase 32 (`records.jsonl` and `summary.md`), the 4 of Phase 33 (`diag.jsonl`, `lm2.jsonl`, `nonpar.jsonl` and `exploratory.md`), the 9 of Phase 34 (`draws_check.md`, `partN.jsonl`, `runs.jsonl`, `analysis.jsonl`, `candidates.jsonl`, `summary.md`, `expectations.md`, `exploratory.md` and `exploratory_N.jsonl`) and the 6 of Phase 35 (`check.jsonl`, `null.jsonl`, `null.md`, `toy.jsonl`, `records.jsonl` and `summary.md`). Phase 36 adds none: its records are in the folders `phase36/listfirst/`, `phase36/strength/`, `phase36/inference/`, `phase36/pcf/`, `phase36/formula/` and `phase36/enigh/`, and no file is directly under `phase36/`. Phase 37 adds 15: `laws.json`, `laws_d1.json`, `laws_d2.json`, `laws_d3.json`, `draws_check.md`, `runs.jsonl`, `analysis.jsonl`, `candidates.jsonl`, `formula.jsonl`, `expectations.md`, `summary.md`, `posthoc.md`, `snr.md`, `new_curve_n.png` and `new_curve_d.png`. Phase 38 adds 13: the 4 files of its laws (`laws.json`, `laws_d1.json`, `laws_d2.json` and `laws_d3.json`) and the 9 of its run (`draws_check.md`, `runs.jsonl`, `analysis.jsonl`, `candidates.jsonl`, `formula.jsonl`, `extras.jsonl`, `split.jsonl`, `expectations.md` and `summary.md`). Phase 39 adds 4: `runs.jsonl`, `splits.jsonl`, `expectations.md` and `summary.md`. Two reports written later from earlier records add 2: `phase37/figures_se.md` and `phase39/shape.md`. Phase 40 adds 7, which lie in subfolders and are named in the list `EXTRA` of `verify_checksums.py`: `dev/records_37.jsonl`, `dev/records_38.jsonl`, `dev/pooled.jsonl`, `dev/report.md`, `dev/region_se.md` (written later from the same records by `phase40_region_se.py`), `size/records.jsonl` and `size/report.md`. The calibration committed with the specification of Phase 42 (`phase42/calibration.json`) and the scoping note of Phase 43 with its two files of numbers are not results of the chain: `clear_results.py` keeps them and they have no checksum. Phase 41 adds 6: `app.jsonl`, `report.md`, `expectations.md`, `shape.jsonl` and `shape.md`, and the compressed records `mc.jsonl.gz`, which `clear_results.py` lists by name. The 22 files beyond the 315 are the two figures of Phase 42 (`multi_cover.png`, `multi_ratio_n.png`); 12 of Phase 44 (`app.jsonl`, `b399.jsonl`, `ctrl.jsonl`, `size.jsonl`, `survey.jsonl`, the compressed `mc.jsonl.gz`, `report.md`, `expectations.md`, `facts.md` and the three figures `p44_*.png`); and 8 of Phase 45 (`app.jsonl`, `report.md`, `expectations.md`, `facts.md` and the four checkpoints of the resamples in `ckpt/`, which `clear_results.py` lists by name and which are hashed as they are). The list was last written after the records of Phase 45 were committed, and 337 of 337 files matched. The file was written by this command again after the records of Phase 38 were committed (commit `992a363`), which added those 9 lines and changed no other, again after those of Phase 39 (commit `29db2cf`), which added these 4 and changed no other, and again after those of Phase 41, which added 14 and changed no other, and once more for `dev/region_se.md`, one line, and after the records of Phase 42 (`mc.jsonl`, `sens.jsonl`, `b399.jsonl`, `app.jsonl`, `report.md`, `expectations.md` and `facts.md`), which added these 7 and changed no other; `phase42/calibration.json`, committed with the specification, is kept by `clear_results.py` and has no line. `phase29/candidates.jsonl` is ignored by git and has no line in the list: `clear_results.py` lists it where it exists, and the committed copy, `phase29/candidates.jsonl.gz`, has an extension the script does not list, so it has no checksum either (its SHA-256 is that of the blob in commit `219623e`). The script does not list files in subfolders or with other extensions, so the committed trial folders of Phases 18, 19, 21, 24, 25, 26, 27, 30, 31, 34, 37, 38 and 39, the records and reports of Phase 36, the pilot of Phase 37 (`phase37/pilot/`), the check at n = 32,000 and the development records of Phase 37 (`phase37/cfdev/`), the smoke tests of Phase 28 and the search caches of Phases 26, 27, 28, 30, 31, 34, 37, 38 and 39, the logs of Phases 38 and 39 (`phase38/logs/`, `phase39/logs/`), `phase21/metrics.log` and the `.log`, `.txt` and `.py` files of `phase22_checks` have no checksum and are not removed by `clear_results.py`. On the machine that produced them the text files do not all have the same line endings (§8); the hashes do not depend on that.

| File | Records | Notes |
|---|---|---|
| `phase2/runs.jsonl` | 285 lines = 280 runs + 5 superseded error records | the first attempt at 5 runs failed inside a refit ("array must not contain infs or NaNs"); the resume redid them, and the report uses the 280 good rows |
| `phase2/summary.md` | | |
| `phase3/runs-0.jsonl`, `runs-1.jsonl` | 150 + 150 | two shards |
| `phase3/summary.md` | | |
| `phase4/runs-breadth-0.jsonl`, `-1`, `-2` | 142 + 143 + 3 = 288 | the three runs of `-2` (D1, log law, seeds 2, 5, 8) were completed by a separate invocation; the analysis reads every `runs-*.jsonl` and the 288 keys are distinct |
| `phase4/runs-nscale-0.jsonl`, `-1` | 72 + 72 | |
| `phase4/runs-nomax-0.jsonl`, `-1` | 24 + 24 | |
| `phase4/runs-cf-0.jsonl`, `-1` | 24 + 24 | |
| `phase4/runs-headline-0.jsonl` | 570 | seeds 12–49 of the 15 headline cells |
| `phase4/analysis.jsonl` | 1,098 | one row per search run; selection with the pilot robust weight |
| `phase4/separation.json` | 523 lines | one entry per cell, with the closest wrong formula and the margin at each n. Computed on 2026-10-01 and not recomputed after the change of statistic: its inputs are the candidate formulas and noise-free draws, not the J statistics, but that a rerun reproduces the file was not checked |
| `phase4/summary.md`, `fig_nscale_light.png`, `fig_nscale_dark.png`, `fig_separation_light.png`, `fig_separation_dark.png` | | |
| `phase5/inference.jsonl` | 10,242 lines = 10,241 fits + 1 error row | per (run, tree, sample), on 629 of the 630 breadth runs; the error row is the run whose fresh-sample refit failed numerically |
| `phase5/split.jsonl` | 672 | |
| `phase5/identification.jsonl` | 630 | one per breadth run (288 + 342 headline additions) |
| `phase5/discrete.md`, `phase5/summary.md` | | |
| `phase6/runs-0.jsonl`, `analysis.jsonl` | 140 + 140 | 7 laws × 20 seeds |
| `phase6/summary.md`, `ak.json`, `ak.md`, `engel.json`, `engel.md`, `engel_synthetic.md` | | |
| `phase7/runs-budget.jsonl`, `analysis.jsonl` | 88 + 352 | 88 runs × 4 arms |
| `phase7/budget.md` | | |
| `phase8/commonscale.jsonl` | 1,050 | one row per saved Phase 4 run with n ≤ 10,000, with the selection under each of the five statistics |
| `phase8/summary.md` | | written by `phase8_commonscale.py --report` |
| `phase8/runs-hetero.jsonl` | 360 | the searches of the heteroskedastic design: 3 values of het × 2 laws × 2 sample sizes × seeds 0–29, with the fronts |
| `phase8/hetero.jsonl` | 360 | one analysis row per search run |
| `phase8/hetero.md` | | written by `phase8_hetero.py --part report` |
| `phase8/sandwich.jsonl` | 360 | one row per run of the heteroskedastic design, regenerated from its seed: the extreme eigenvalues that measure the estimated weight against its limit |
| `phase8/sandwich.md` | | written by `phase8_sandwich.py` in the same invocation |
| `phase9/runs-main-0.jsonl`, `runs-main-1.jsonl` | 135 + 135 | new searches of the main grid: seeds 12–29 of the fifteen breadth cells that had 12 seeds, with the plain and distilled fronts |
| `phase9/runs-ladder-0.jsonl`, `runs-ladder-1.jsonl` | 90 + 90 | D1 with π ∈ {0.2, 0.3, 0.5} × log and power laws × seeds 0–29 |
| `phase9/runs-heldout-0.jsonl`, `runs-heldout-1.jsonl` | 241 + 239 | the held-out cells: four held-out laws on D1; the log and power laws and the four held-out laws on D7 and D8; seeds 0–29 |
| `phase9/analysis.jsonl` | 1,560 | one row per run (the 930 above and the 630 Phase 4 breadth runs): the selection under the three candidate sets and the diagnostic for the method's pick. The 180 rows of the laws 2 log(1 + 1.5x) and 3(1 − exp(−0.8x)) were recomputed on 2026-12-06 with the corrected count of constants (three on the tree of each); the other rows are those of 2026-12-04 |
| `phase9/summary.md` | | written by `phase9.py --part report` |
| `phase10/enigh.json`, `enigh.md` | 24 entries | ENIGH Engel curves: per share and subsample, the saved fronts (`searched`), the selection, the identification report and the tests of the two textbook forms |
| `phase10/enigh_holdout.json`, `enigh_holdout.md` | 8 entries | the hold-out check: the selection on one half of the sampling units and the AR statistics on the other |
| `phase10/runs.jsonl` | 22 | orange juice: one row per product and set of controls (the selection, the report, the tests of the two textbook forms; no fronts) |
| `phase10/independence.jsonl` | 22 | the S statistics of the two textbook forms and of the selected form with an unclustered weight |
| `phase10/summary.md` | | written by `phase10_oj.py --part report` |
| `phase11/checks.md`, `checks.json` | | the checks of the applications, written by `phase11_checks.py --part report` from `phase11/parts/` |
| `phase11/parts/*.json` | 12 files | one per part of `phase11_checks.py` (`figure`, `critical`, `holdout`, `bic_enigh`, `bic_enigh_extra`, `bic_oj`, `bic_verdicts`, `bic_ar`, `optimizer`, `optimizer_set`, `optimizer_set_16`, `optimizer_set_64`); in a subfolder, so not among the files `clear_results.py` lists nor in the checksums |
| `phase11/enigh_food.png`, `enigh_food_subsamples.png` | | copies of the record's figure `paper/figures/enigh_food.pdf` and of the same for the two subsamples; the first was drawn again after `phase12_apps.py`, with the selection of the method |
| `phase11/arms.jsonl` | 1,560 | one row per Phase 9 run: every distinct candidate with its sources, refit, J and score, and the pick of each of the five candidate sets; the same 180 rows recomputed on 2026-12-06 |
| `phase11/arms.md` | | written by `phase11_arms.py --part report` |
| `phase11/population.json` | 3 entries | the calibrated simulation's planted laws: the constants fitted on the ENIGH sample, J, and the moments of the residuals before and after recentring |
| `phase11/calibrated-A.jsonl` | 1,500 | 500 replications × 3 planted laws: n, K, and for each of the three forms S, J, p and the constants |
| `phase11/calibrated-B.jsonl` | 60 | 20 replications × 3 planted laws: the whole record of `run_one` (fronts, selection, report, tests) with the recovery flag and the distance to the planted law |
| `phase11/calibrated.md` | | written by `phase11_calibrated.py --report` |
| `phase11/rerun-p2-0.jsonl`, `rerun-p2-1.jsonl` | 100 + 100 | the units of Phase 2, part "main": the plain and one-step fronts and the selection from each under both rules |
| `phase11/rerun-p3-0.jsonl`, `rerun-p3-1.jsonl` | 150 + 150 | the units of Phase 3: every method as rerun, the distilled fronts (and on D2 the plain and one-step fronts) and the selection from each under both rules |
| `phase11/rerun.md` | | written by `phase11_rerun_report.py` |
| `phase11/oj.jsonl` | 22 | the orange-juice runs again, 11 products × 2 sets of controls: the fronts of both searches, every distinct candidate with its refit, J and score under ln n and under ln(weeks), the selection and the report under each, the S tests of the two textbook forms |
| `phase11/oj.md` | | written by `phase11_oj.py --part report` |
| `phase12/DECISION.md` | | the rule that names the method, committed before the results, with the outcome added after them; not a result file: `clear_results.py` leaves it and the checksums do not list it |
| `phase12/laws.json` | 12 laws | the random laws, with the generator seed, the number of trees drawn (1,715) and the reasons for which the others were discarded; committed with `phase12.py` before the first search |
| `phase12/runs.jsonl` | 748 | the searches of the confirmatory evaluation: 380 on the laws of the main grid, 80 on the held-out laws, 288 on the random laws, with the plain and distilled fronts and the search times |
| `phase12/arms.jsonl` | 748 | one row per run: every distinct candidate with its sources, refit, J and score; the selection of each of the six candidate sets and of the menu with a test; the report of the primary set; the errors of the sieve curve |
| `phase12/summary.md` | | written by `phase12.py --part report` |
| `phase12/inference.jsonl` | 688 = 686 estimated + 2 error rows | one row per one-regressor run: the selected formula estimated on the selection sample (A) and on an independent one (B) |
| `phase12/inference.md`, `oracle.md` | | written by `phase12_inference.py --report` and by `phase12_oracle.py` |
| `phase12/facts.json` | | the counts that the text of the record supplement's Section S6 quotes and `summary.md` does not print; written by `phase12_tables.py` |
| `phase12/enigh_bases.json`, `enigh_bases.md` | 7 variants | food at home on ENIGH with K = 8, 16, 24, 48 and in three groups of household size |
| `phase12/apps_fes.jsonl`, `apps_enigh.jsonl`, `apps_holdout.jsonl`, `apps_oj.jsonl`, `apps_ak.jsonl`, `apps_calibrated.jsonl` | 21, 24, 8, 22, 2, 60 | the applications selected again with the plain front and the templates: per run, the saved selection (`old`), the new one (`new`), whether they are the same and how far apart, and the fixed-form tests recomputed against the saved ones |
| `phase12/apps.md` | | written by `phase12_apps.py --part report` |
| `phase12/ak_method_front.json`, `ak_method.json`, `ak_method.md` | 1 front of 6 formulas; 2 instrument sets | the Angrist–Krueger run with the candidates of the method: the front of its one plain search, and the selection, scores and report for each instrument set |
| `phase13/decomp.md` | | the three outcomes of the confirmatory evaluation kept apart; written by `phase13_decomp.py` |
| `phase13/band.jsonl`, `band_Jplus2.jsonl`, `band_J10.jsonl` | 688 each | one row per one-regressor run of Phase 12 and choice of the sieve dimension: J, the critical value, whether and where the band contains the law, its half-widths, the errors of the sieve curve on the grid, and whether the formulas selected by candidate sets c and a lie inside it |
| `phase13/band.md` | | written by `phase13_band.py --report` |
| `phase13/untrimmed.jsonl`, `untrimmed.md` | 688 | one row per one-regressor run of Phase 12: the report of the method computed again, with the verdict under the trimmed and under the untrimmed distance; the summary is written by `phase13_untrimmed.py --report` |
| `phase13/selfcheck.jsonl`, `selfcheck.md` | 688 | one row per one-regressor run of Phase 12: the S statistic of the selected form computed again and the one stored by Phase 12, the verdict of Phase 12, and the trimmed and untrimmed distances to the report's reference function of the S-minimizing fit of the selected form (`self_*`) and of the fit that the selection scored (`scored_*`); the summary is written by `phase13_selfcheck.py --report` |
| `phase13/poolreport.jsonl`, `poolreport.md` | 688 | one row per one-regressor run of Phase 12: the report computed for the pool, with the verdict under the trimmed and the untrimmed distance, the numbers of candidates and of formulas in the confidence set, the largest distances, the pool's recovery, error and coverage, the method's verdict and whether the two selections coincide; the summary is written by `phase13_poolreport.py --report` |
| `phase13/plainsr.jsonl`, `plainsr.md` | 748 | one row per run of Phase 12 (688 with one regressor, 60 with two): the formula PySR picks from its squared-error front, whether it has the form of the law and its error, next to the method's recovery and error and the error of the sieve curve; both written by `phase13_plainsr.py` |
| `phase13/formulaband.jsonl`, `formulaband.md` | 688 | one row per one-regressor run of Phase 12: the numbers of candidates and of forms in the formula confidence set, the number of accepted proposals, whether the set is empty, whether the band contains the law on the whole grid and on what share of it, the half-widths and the largest miss in sd of the law, with the recovery, error and verdict of Phase 12; the summary is written by `phase13_formulaband.py --report` |
| `phase13/weight.md` | | recovery of the form at five weights of the structure term, for the method and for the pool; written by `phase13_weight.py`, which keeps no records |
| `phase13/reruns.jsonl`, `reruns_arms.jsonl` | 456 each | the repeated plain searches (152 runs × 3 repetitions, with the fronts and the search times) and their scoring as candidate set c (the selection, recovery, error, verdict and the full report) |
| `phase13/reruns.md` | | written by `phase13_reruns.py --report` |
| `phase13/fullset.jsonl`, `fullset.md` | 688 | one row per one-regressor run of Phase 12: the verdict of Phase 12, the AR statistic of the selected form at its reported constants and whether they are accepted, the sampled diameter of the accepted set (trimmed and untrimmed), whether an accepted constant is at the bound, the numbers of forms and of accepted proposals, the verdict over the whole set (`verdict_fullset`), the distances from the law to the reference function, and, on the 152 runs of the subset, the grid diameters of the two-constant forms (`benchmark`); the summary is written by `phase13_fullset.py --report` |
| `phase13/conditions.jsonl` | 688 | one row per one-regressor run of Phase 12: the extreme eigenvalues, condition number and rank of the pilot weight, whether the selected formula has a pole or leaves the envelope between sample points or explodes beyond the sample, and J of the true form from the standard starts and from the oracle start |
| `phase13/unguarded.jsonl` | 688 | one row per one-regressor run of Phase 12: the verdict, the S statistic, the size of the confidence set and whether the true form is in it, without the guards and with them (`*_guarded`) |
| `phase13/conditions.md` | | written by `phase13_conditions.py --report` from the two files above and, for its §5, from `phase12/arms.jsonl` |
| `phase13/guards.md` | | twelve runs with each guard removed alone; written by `phase13_guards.py`, which keeps no records |
| `phase13/union.jsonl`, `union.md` | 152 | one row per run of the subset of `phase13_reruns.py`: the numbers of pooled front members and of candidates, the selection from the pooled set with its recovery, error and verdict, and the scoring times; the summary is written by `phase13_union.py --report` |
| `phase14/laws.json` | 41 laws | the eleven laws outside the class and the thirty new random laws, with the two generator seeds, the number of trees drawn (31,404) and the reasons for which the others were discarded; committed with `phase14.py` before the first search |
| `phase14/runs.jsonl` | 708 | the searches of the second evaluation: 440 on the laws outside the class at n = 2,000, 88 at n = 8,000 and 180 on the new random laws, with the plain front, the search's own pick and the search time |
| `phase14/arms.jsonl` | 708 (4.5 MB) | one row per run, as in `phase12/arms.jsonl`: every distinct candidate with its refit, J and score, the selections, the report of candidate set c, with the search's own pick and the search time |
| `phase14/analysis.jsonl` | 708 | one row per run: the errors of the method, the search's own pick, the templates alone, the sieve curve and the penalized sieve on the sample, on a fresh sample and for the derivative; the coverage and half-width of the two sieve bands and of the band from the formula confidence set |
| `phase14/summary.md` | | written by `phase14.py --part report` |
| `phase15/laws.json` | 12 laws | the twelve laws outside the class of the third evaluation (four fixed, eight drawn, with `lam`) and the generator seed; the four textbook laws are not stored, they are those of `src/symiv/dgp/`; committed with `phase15.py` and `src/symiv/reduced_form.py` before the first search |
| `phase15/runs.jsonl` | 512 | the searches of the third evaluation: 384 on the laws outside the class and 128 on the textbook laws, with the plain front, the search's own pick and the search time |
| `phase15/arms.jsonl` | 512 (3.2 MB) | one row per run, as in `phase14/arms.jsonl`: every distinct candidate with its refit, J and score, the selections, the report of candidate set c, with the search's own pick and the search time |
| `phase15/analysis.jsonl` | 512 | one row per run: the run's key (`grid`, `design`, `law`, `n`, `seed`, `setting`, `params`), `verdict` (the report's), `first_stage_F`, `coverage`, `recovered`, `error` (`method` and `sieve`, RMS error over the sample in sd of the law) and `check` (`dev`, the control-function deviation; `stat`, `df` and `p` of its Wald test). The amended verdict is not stored: it is `verdict == "identified"` and `check.dev <= 0.10` |
| `phase15/summary.md` | | written by `phase15.py --part report` |
| `phase15/exploration.jsonl` | 1,396 | the exploration on which the rule was chosen, not a pre-specified analysis: one row per one-regressor run of Phase 12 (688, `phase` = 12) and per run of Phase 14 (708, `phase` = 14), with the verdict, the recovery and the error of the method's selection and the `check` fields as above |
| `phase15/exploration.md` | | written by `phase15_exploration.py` in the same invocation |
| `phase15/enigh_check.json`, `enigh_check.md` | 24 cells | the check on the Engel curves of ENIGH 2022, not pre-specified: per share and sample, for the selection of the method (`new`) and of the larger candidate set (`old`), the formula, the stored verdict, the deviation and n; both written by `phase15_enigh.py` |
| `phase16/runs.jsonl` | 384 | the searches of the fourth evaluation: 288 on the laws outside the class and 96 on the textbook laws (96 runs in each of the cells `strong8`, `het8`, `medium2`, `medium8`, the field `setting`), with the plain front, the search's own pick and the search time |
| `phase16/arms.jsonl` | 384 (2.4 MB) | one row per run, as in `phase15/arms.jsonl`: every distinct candidate with its refit, J and score, the selections, the report of candidate set c, with the search's own pick and the search time |
| `phase16/analysis.jsonl` | 384 | one row per run, with the fields of `phase15/analysis.jsonl`: the run's key (`grid`, `design`, `law`, `n`, `seed`, `setting`, `params`), `verdict`, `first_stage_F`, `coverage`, `recovered`, `error` (`method` and `sieve`) and `check` (`dev`, `stat`, `df`, `p`). The amended verdict is not stored: it is `verdict == "identified"` and `check.dev <= 0.10` |
| `phase16/summary.md` | | written by `phase16.py --part report` |
| `phase17/laws.json` | 32 laws | the thirty-two laws outside the class of the fifth evaluation, eight from each of four families (`name`, `family` = `wave`, `step`, `level` or `bump`, `expr`, `lam` for the waves, `group` = `out`), and the generator seed (20261220); the four textbook laws are not stored, they are those of `src/symiv/dgp/`; in the run records the drawn laws carry the prefix `p17_`; committed with `phase17.py` before the first search |
| `phase17/runs.jsonl` | 1,420 | the searches of the fifth evaluation: 1,120 on the laws outside the class (`grid` = `out`; 160 in each of the cells `strong`, `D9`, `D7`, `D8`, `het`, `D2`, `strong8`, the field `setting`), 140 on the textbook laws (`in`; 20 per cell) and the 160 second searches of the cell `strong` (`rep`); the run's key (`grid`, `design`, `law`, `n`, `seed`, `setting`, `params`), `gens`, `K`, `fronts` (`plain`, and `distill` in the 320 runs of `strong` and `D9` on the laws outside the class, each with the formulas, their complexities and the search's own pick), `times` (seconds per search) and `errors` (empty in every row) |
| `phase17/arms.jsonl` | 1,420 (14.3 MB) | one row per run, as in `phase12/arms.jsonl`: every distinct candidate with its refit, J and score (`candidates`), the selections of the candidate sets (`arms`: c, a, b, f, e, p; without a distilled front the sets with one reduce to those without), the report of candidate set c (`diagnostic`), the search's own pick, the search time and the scoring times (`secs`), and `fitted`, the fitted formula of every candidate, from which the smallest error among the candidates is computed |
| `phase17/analysis.jsonl` | 1,420 | one row per run: the run's key, `verdict` (the report's), `first_stage_F`, `n_in_set`, `coverage`, `recovered`, `n_candidates`, `expr` and `form` (the selected formula and its form), `check` (`dev`, the control-function deviation; `stat`, `df` and `p` of its Wald test), `error` (RMS error over the sample in sd of the law: `method`, `sieve`, `pen`, `kiv`, `cf`, the selections of the candidate sets `b`, `e` and `a`, and `oracle`, the smallest error among the candidates of set c), `error_fresh` and `error_deriv` (the same without `oracle`, on a fresh sample and for the derivative; not in the 160 rows of the second searches), `fullset` (`verdict`, `diameter`, `n_forms`, `at_bound`: the verdict over the whole accepted set, in the 725 rows of the grids `out` and `in` that the report calls concordant), and `secs`. The amended verdict is not stored: it is `verdict == "identified"` and `check.dev <= 0.10` |
| `phase17/summary.md` | | written by `phase17.py --part report` |
| `phase17/size.jsonl` | 640 blocks = 16,000 samples | the size study: one row per block of 25 samples (`cell`, one of the eight designs; `law`; `block`, 0 to 19), with `rows`, one entry per sample: `K` and, for each variant (`both`, `cap`, `envelope`, `none`), the Anderson–Rubin statistic at the true constants and the S statistic; 80 blocks per design |
| `phase17/size.md` | | written by `phase17_size.py --part report` |
| `phase17/sensitivity.jsonl` | 2,560 | the sensitivity study: one row per run and variant (320 runs × 8 variants: `default`, `K = 7`, `K = 26`, `w = 0`, `w = 0.25`, `w = 1`, `C = 5`, `C = 20`), with `setting`, `law`, `seed`, `variant`, `K`, `expr` (the selected formula), `error`, `verdict`, `dev` and `secs`; no row has an error |
| `phase17/sensitivity.md` | | written by `phase17_sensitivity.py --part report` |
| `phase17/enigh_use.json`, `enigh_use.md` | 8 cells (4 samples × 2 weightings) | the functionals of the food-at-home Engel curve on ENIGH 2022, not pre-specified. The JSON file has `sizes` (the five samples, with the one that is dropped), `fronts` (the plain front of each sample, its origin and the search time), `analysis` (per cell: the selection, the verdict, the S statistic and its critical value, the candidates, `check` and `amended_verdict`, `set` and `set_range`, the forms of the confidence set and the range of each functional over them, `estimators`, the functionals of each estimator, `quantiles`, `seconds`), `bootstrap` (per cell: the seed, the replications used and failed, the draws and the intervals) and `verification` (the comparison with the saved selection of `phase12/apps_enigh.jsonl`). The field `analysis.*.first_stage_weighted` of the weighted cells is wrong and is used nowhere: the function that computes it (`weighted_first_stage`) takes the logarithm of a regressor that is already in logarithms; no table, summary or text reports it, and `first_stage_F` is not affected. Both files are written by `phase17_enigh.py` |
| `phase18/laws.json` | 28 laws | the drawn laws of the sixth evaluation: twenty outside the class (four from each of the families `wave`, `step`, `level`, `bump` and `xwave`) and eight random laws inside it (`laws`), the two generator seeds (`out_seed` 20261222, `in_seed` 20261223), the number of trees tried for the laws inside the class (`tried`, 15,896) and the reasons for which trees were rejected (`reasons`); the four textbook laws are not stored; in the run records the drawn laws carry the prefix `p18_`; committed with `phase18.py` before the first search |
| `phase18/runs.jsonl` | 2,560 | the searches of the sixth evaluation, one row per search: the sample's key (`grid`, `design`, `law`, `n`, `seed`, `setting`, `params`), `search` (`s1`, `s2`, `s3`: 512 each; `m`, `e`, `f`: 256 each, cells `strong` and `het`; `u100`, `unorm`: 128 each, cell `strong`), `kind`, `front` (the formulas, their complexities and the search's own pick) and `secs`; no search failed |
| `phase18/arms.jsonl` | 512 (12.8 MB) | one row per sample: `cands` (every distinct candidate of the sample, refitted and scored once), `sets` (for each candidate set `c1`, `c2`, `c3`, `p3`, `b`, `s1only`, `s3only`, `m`, `e`, `f`, `a`, `o`: the selection, the report and the check), `units` (the two searches on rescaled data), `searches`, `search_errors`, `set_errors`, `counts`, `K`, `weight_rank` and `secs` |
| `phase18/analysis.jsonl` | 512 (5.7 MB) | one row per sample: the key, `family` and `lam` of the law, `est` (the errors of every selection, standalone estimator and baseline: in the sample, on a fresh sample, for the derivative, over the central 80% of x), `sets` (the verdicts, with and without the guards, and the check), `stability` (the three single searches against one another), `fullset` (the verdict over the whole accepted set, where the report is concordant), `first_stage_F`, `absent_baselines`, `times`, `failures` and `secs`. The amended verdict is the report concordant and the deviation at most 0.10 |
| `phase18/summary.md` | | written by `phase18.py --part report`; 1,850 lines |
| `phase18/stable_check.jsonl` | 512 | the reduced-form check of the selections of `p3`, `c1`, `c2` and `c3` with the stable version, one row per sample (`key`, `grid`, `sets`, `sig`, `secs`); written by `phase18_expectations.py --part stable` |
| `phase18/expectations.md` | | the fifteen expectations scored as worded, the same with the stable check, things a reader should know, and the comparison of 159 numbers with `summary.md`; written by `phase18_expectations.py --part report` |
| `phase18/byseed.md` | | the three primary outcomes by seed and the distinct draws of each of the six evaluations; written by `phase18_byseed.py` |
| `phase19/audit.jsonl` | 216 | the optimization audit, one row per run of the subset of Phase 17: the key, `K`, `critical`, `n_candidates`, `reproduction` (whether the saved report is reproduced: 215 of 216), `selection` (the J of every candidate minimized again), `items` (the S of every candidate, as in the report and with the larger search), the verdict, the size of the set, the largest distance and the error before (`v0`, `n_in_set0`, …) and after (`v1`, …), `selection_changed`, and the times |
| `phase19/audit.md` | | written by `phase19_audit.py --part report` |
| `phase19/stat_sets.jsonl` | 216 | the report of each run of the subset under the conventional, the guarded and the calibrated statistic (`conventional`, `guarded`, `calibrated`), with `items`, `critical`, `error`, `quantile_fallbacks` and `secs` |
| `phase19/stat_size.jsonl` | 960 blocks = 4,800 samples | the size and power study: one row per block of 5 samples (`cell`, one of `D1`, `het`, `D2`, `D7`, `t3`; `law`; `n`; `block`), with `rows`, one entry per sample and K, and the times; 800 blocks at n = 2,000 and 160 at n = 8,000; 71 quantiles computed by simulation where Imhof's method failed |
| `phase19/stat.md` | | written by `phase19_stat.py --part report`: Part 1 from `stat_sets.jsonl` (not pre-specified), Part 2 from `stat_size.jsonl` (specified before its samples were drawn) |
| `phase19/fullset.jsonl` | 216 | the positive verdict at three levels, one row per run of the subset: `verdict`, `n_in_set`, `singleton`, `error`, `max_distance`, `saved_fullset` (the verdict of `phase13_fullset.work` stored by Phase 17), `level2` (the diameter over every accepted constant, and the ranges of the functionals) and `secs` |
| `phase19/fullset.md` | | written by `phase19_fullset.py --part report` |
| `phase20/weighted_front.json` | 1 front | the weighted search on the ENIGH sample: `plain` (8 formulas), `plain_pick`, `seconds` (385), `origin` |
| `phase20/weighted.jsonl` | 8 | one row per unit: the analyses `analyse:UU`, `UW`, `WU`, `WW` (search unweighted or weighted, tests unweighted or weighted) with the selection, the report, the weighted and unweighted check and the amended verdict; the two bootstraps of the cell `UW` (`boot:UW:psu`, `boot:UW:stratified`, 200 replications); and two trial units with 6 replications (`…:B6`), which the summary does not use |
| `phase20/weighted.md` | | written by `phase20_weighted.py --part report` |
| `phase20/stability_fronts.json` | 5 fronts | the five unseeded searches on the ENIGH sample, keyed `1` to `5` |
| `phase20/stability.jsonl` | 7 | `analyse:1` to `analyse:5` (each front with the templates), `analyse:pooled` (the five fronts pooled with the templates) and `compare` |
| `phase20/stability.md` | | written by `phase20_stability.py --part report` |
| `phase20/exclusion.jsonl` | 17 | one row per shape and size of the violation (`direction` `lin` or `sq`; `gamma_pp` 0, ±0.25, ±0.5, ±1, ±2): the slope of the reduced form, the selection, the report, the check and the functionals (`analysis`) |
| `phase20/exclusion_quad.jsonl` | 4 | the units `lin:-1`, `lin:-2`, `sq:+1` and `sq:+2` with the quadratic form and the Working–Leser line fitted and tested (`wl`, `quad`) |
| `phase20/exclusion.md` | | written by `phase20_exclusion.py --part report` |
| `phase20/uncertainty.jsonl` | 69 | 64 units of the design (`alt:`, `env:` and `sievej:` for each of four samples and two weightings; `envp:` for each of the eight forms of the pooled set, five rows each) and five trial units with fewer replications (`…:B10`, `…:B3`, `…:B100`), which the summary does not use; each row has `point`, `interval`, `sd`, `B`, `seed`, `failed`, `used` and the times |
| `phase20/uncertainty.md` | | written by `phase20_uncertainty.py --part report` |
| `phase20/rank.jsonl` | 66 | the rank safeguard: 2 units on the Angrist–Krueger data (`kind` `ak`), 4 on the demonstration of `phase5_discrete.py` (`demo`), 60 saved runs of design D4 (`d4`); `K`, `rank`, `raw_columns`, `raw_rank`, the saved verdict, the flags and the number of candidates that are not testable |
| `phase20/rank.md` | | written by `phase20_rank.py --part report` |
| `phase20/oj.jsonl` | 110 | orange juice: one row per product, set of controls and covariance (`cov`: `indep`, `week`, `hac4`, `hac8`, `hac13`), with the scored candidates, the selection under both BIC terms, the benchmarks and the moving-block bootstrap (`mbb`) |
| `phase20/oj_audit.jsonl` | 20 | the S statistics of 20 units minimized again with more starts |
| `phase20/oj.md` | | written by `phase20_oj.py --part report`; its section on the domain reads `domain.jsonl` |
| `phase20/domain.jsonl` | 420 | one row per formula reported in an application (`source`, `label`, `expr`): where it is defined and finite, the households with a predicted share below 0 or above 1, poles in the sample, kinks and the quartiles near a kink; rewritten by each run of `phase20_domain.py --part run` |
| `phase20/domain.md` | | written by `phase20_domain.py --part report` |
| `phase20/figure.json`, `figure.md`, `enigh_food_forms.png` | 1 figure | what Figure S6 of the record supplement draws (the interval, the selected formula, the saved one, the other forms, the curves, the quartiles), its description, and a PNG copy of `paper/figures/enigh_food_forms.pdf`; written by `phase20_figure.py` |
| `phase21/metrics.jsonl` | 3,552 | the re-analysis: one row per run of Phases 12 (688 one-regressor runs), 14 (708), 15 (512), 16 (384) and 17 (1,260 of the design), keyed by `uid` and `ev`: `c` and `b` (the errors of the method's selection and of the templates alone, in the sample, on a fresh sample and for the derivative), `dist_cb`, `c_form_is_template`, `check_b` (the reduced-form check of the selection of the templates alone) |
| `phase21/tplreport.jsonl` | 3,552 | the identification report with the templates as the only candidates, one row per run: `verdict`, `S_selected`, `critical`, `max_distance`, `n_in_set`, `n_checked`, `max_untrimmed`, `ar_reaches_bound` |
| `phase21/summary.md`, `bylaw.md` | | written by `phase21_reanalysis.py --part report`; `summary.md` has sections 1 to 5 and 7 |
| `phase21/chronology.md` | | written by `phase21_chronology.py` from the git history and from run logs that are not in the repository (§8) |
| `phase22_checks/stable.jsonl` | 9,911 | the reduced-form check recomputed, one row per saved selection, by `group`: `p15` 512, `p16` 384, `p17` 1,420, `explore` 1,396, `sens` 2,560, `p21b` 3,552, `app15` 48, `app17` 8, `appw` 8, `appx` 17, `apps` 6; each row has the selected formula (`expr`), the saved deviation (`saved`), the deviation as coded now (`coded`) and the stable one (`stable`), with the verdict of the report |
| `phase22_checks/stable.md` | | written by `phase22_stable.py --part report`; `stable_report.log` in the same folder is a copy of it |
| `phase22_checks/defect_a_rows_v2.jsonl` | 1,420 | the examination of the first defect: for each run of Phase 17, the deviation as saved, as coded and under variants of the projection (`perm`, `fd`, `fd_qr`, `fd_svd8`, `an`, `an_svd8`); written by `defect_a_cf_deviation.py --part run`; `defect_a_report.txt` is the print-out of its summary |
| `phase22_checks/defect_b_p13.jsonl`, `defect_b_size.jsonl`, `defect_b_p17.jsonl` | 22, 32, 16 | the examination of the second defect: unguarded reports of Phase 13 recomputed (22 of 22 the same), blocks of the size study of Phase 17 recomputed (largest difference 0), unguarded reports of runs of Phase 17 (16 rows, where the time budget stopped the step); `events` counts the exceptions inside `ar_statistic` |
| `phase23/cand_errors.jsonl`, `diagnosis.md` | 512 | an exploratory diagnosis of the selection misses of Phase 18, not pre-specified and not used in the record or in README §12: for every candidate of every sample of Phase 18, the error of its saved fitted formula on the sample drawn again from its seed (`experiments/phase23_diagnosis.py --part errors`, with no search and no refit), and the tables that `--part report` writes from those rows and the records of Phase 18 |
| `phase24/draws_check.md` | | the check of the draws of the replication of the sixth evaluation, written by `phase24.py --part check` and committed with the specification (`7276efb`) |
| `phase24/runs.jsonl` | 3,456 | the searches of the replication, one row per search: the sample's key (`grid`, `design`, `law`, `n`, `seed`, `setting`, `params`), `search` (`s1`, `s2` or `s3`), `kind`, `front` (the formulas, their complexities and PySR's pick), `secs`, `seed_index`, `search_seed` |
| `phase24/arms.jsonl` | 1,152 (17.3 MB) | one row per sample: `cands` (every distinct candidate of the sample, refitted and scored once), `sets` (the selection and the report of `c1`, `p3`, `b`, `s3only` and, on the laws inside the class, `o`), `searches`, `counts`, `K`, `weight_rank`, `secs`, `seed_index`, `fresh_seed`, `search_seeds`, `set_errors`, `search_errors` |
| `phase24/analysis.jsonl` | 1,152 (6.7 MB) | one row per sample, with the fields listed in §4.2: the errors of every selection and baseline, the verdicts with the check as coded and with the stable one, the elasticities |
| `phase24/summary.md` | | written by `phase24.py --part report`; 950 lines |
| `phase24/expectations.md` | | the six expectations scored from `analysis.jsonl`, with the dispersion of R7; written by `phase24.py --part expectations` |
| `phase25/trial/` | | the trials of the generation of candidates, not results and not used by the record or by README §12 (§3.4): the trial of the components (`samples.jsonl`, 33 lines, and `summary.md`), which test laws a form of the compositional library reproduces (`contain.json`), the random laws of the trials (`random_laws.json`, read by `phase26.py --part laws`), the three comparisons with their reports (`pensieve.jsonl` 216 lines and `pensieve.md`; `generation.jsonl` 66 lines for 63 samples, `generation.md` and `generation_reading.md`; `selection.jsonl` 34 lines and `selection.md`), the fronts of the generation trial (`gen_cache/`, 63 files), the logs of the trials and `gen_done.txt` (the generation trial was stopped by its time budget of 900 minutes with 27 of its units not run) |
| `phase26/laws.json` | | the random laws of the evaluation over d and n (nine for each d), written by `phase26.py --part laws` before its first search and committed with the specification (`57a384a`) |
| `phase26/trial/` | 21 runs, 21 analysis rows | the trial of the code on trial seed indices (`--trial`), not evidence and never read by the analysis: `runs.jsonl`, `analysis.jsonl`, `summary.md`, `expectations.md`, `draws_check.md` and the fronts (`search_cache/`, 21 files) |
| `phase26/draws_check.md`, `runs.jsonl`, `analysis.jsonl`, `summary.md`, `expectations.md`, `search_cache/` | 1,944 (`runs.jsonl`, 61.4 MB); 1,944 (`analysis.jsonl`, 17.0 MB); 1,944 files in `search_cache/` (6.3 MB) | the evaluation over d and n: the check of the draws, one row per sample with its three searches on the first step and, at n = 1,000, its three on y (the fronts in `search_cache/`, one file per sample with one line per search), the library, every candidate refitted once, the selections of P and of the arms and P's report, then the errors of every arm and baseline, the elasticities and the verdicts; the fields are in §4.2. 0 run records with an error and 0 analysis records with an exception. Committed in `f2f109d`; the search fronts have no checksum |
| `phase26/figures/*.pdf` | | the curves drawn by `phase26.py --part figures`; not in the repository (it ignores PDF files outside `paper/figures/`). Copies of the four (`curve_n_error.pdf`, `curve_n_deriv.pdf`, `curve_d_error.pdf`, `curve_d_deriv.pdf`) are committed in `paper/figures/`; the record includes the two of the function error and the record supplement the two of the derivative error |
| `phase27/draws_check.md` | | the check of the draws of the evaluation over instrument strength (864 hashed seeds of this phase and 216 of the cell of Phase 26 that is its point π = 1, all distinct; 1,728 derived seeds, all distinct; 1,080 distinct arrays of each kind; the mean first-stage R² at each π), written by `phase27.py --part check` and committed with the specification (`4940279`); the job of the phase wrote it again, unchanged |
| `phase27/trial/` | 2 runs, 2 analysis rows | the trial of the code, not evidence: `runs.jsonl`, `analysis.jsonl`, `summary.md`, `expectations.md` and the fronts (`search_cache/`, 2 files) |
| `phase27/runs.jsonl`, `analysis.jsonl`, `summary.md`, `expectations.md`, `search_cache/` | 432 (`runs.jsonl`, 12.3 MB); 432 (`analysis.jsonl`, 3.9 MB); 432 files in `search_cache/` (1.1 MB) | the evaluation over instrument strength, with the fields of Phase 26 and the strength `pi` of each sample; three searches per sample. 0 run records with an error and 0 analysis records with an exception. Committed in `114835f`; the search fronts have no checksum. The four figures of `--part figures` (`phase27/figures/curve_pi_error.pdf`, `curve_pi_deriv.pdf`, `curve_pi_elast_rms.pdf`, `curve_pi_verdict.pdf`) are not in the repository; copies are committed in `paper/figures/`, of which the record includes `curve_pi_error.pdf` |
| `phase28/runs.jsonl` | 24 (1.0 MB) | the procedure P on ENIGH 2022 with two regressors, one row per share and sample (eight shares × `full`, `half1`, `half2`): `share`, `sample`, `n`, `psus`, `K`, `clustered`, `weight_rank`, `work_seed`, `cf_info` (the first step: `J`, `q`, `columns`, `v_columns`, `exogenous`), `lib_top`, `searches` (`c1` to `c3`: `random_state`, `secs`, `n`, `pick`), `cands` (every candidate refitted once: `expr`, `src`, `nodes`, `p`, `J`, `score`, `fitted`, `theta`, `refit_secs`), `n_candidates`, `n_not_finite`, `sets` (the selections of P and of the arms T, LT and ST; on the whole sample, P's report: `S_selected`, `critical`, `verdict`, `n_in_set`, `max_distance`, `ar_intervals`, `se`, `checks` (each other candidate at its S minimizer, with its S, whether it is in the set and its distance), `screened` (the forms not rejected), `check`), `secs`, `run_secs`. 0 errors |
| `phase28/analysis.jsonl` | 16 | one row per share for the whole sample (`part` `full`: `est`, the share, the derivatives and the elasticity of P, the arms and the baselines at the median point and over the interior; `set_range`, the ranges over the forms not rejected with the distinct functions; `median_point`, `interior_box`, `n_interior`, `baseline_info`, `failures`, the times) and one for the hold-out (`part` `holdout`: the selections on the halves and the `directions`, each estimator fitted on one half and tested on the other). 0 exceptions |
| `phase28/summary.md` | | written by `phase28_enigh2.py --part report`; 586 lines (its log says 546) |
| `phase28/figure.json`, `enigh2_food.png` | | what `phase28_figure.py` draws in `paper/figures/enigh2_food.pdf` (the interval of per-capita expenditure, the household sizes 2, 4 and 6, the number of distinct functions, the selected formula and the Working–Leser fit, and for each household size the range of the elasticity and of the household-size effect over the forms, over the interval and at the 5th percentile, the median and the 95th percentile) and a PNG copy of the figure; not fixed in advance |
| `phase28/search_cache/` | 24 files | the fronts of the 72 searches, one file per share and sample with its three searches; a run with these files in place reads them and runs no search (§5.5) |
| `phase29/candidates.jsonl.gz` | 2,376 lines (32.6 MB; 104.3 MB unpacked) | not specified in advance. The gzip copy of `phase29/candidates.jsonl`, which `phase29_candidates.py --part records` writes and git ignores (above the 100 MB limit of the host): one line per sample of Phases 26 (1,944) and 27 (432) with `phase`, `d`, `law`, `group`, `n`, `cell`, `index`, `pi` (Phase 27), `K`, `first_stage_F`, the verdict of P (`verdict`), the recorded selection (`recorded`), the oracle, the errors of the first step (`cf`) and of the sieve (`sieve`), and `cands`: for every candidate of P its `expr`, `fitted`, `src`, `p`, `nodes`, `J`, `score`, `exact`, `selected`, its errors (`error`, `fresh`, `deriv`, `elast_rms`, `elast_med`) and `dist_cf`, `dist_sieve`; the checks `seed_ok`, `selected_ok`, `P_error_ok`, `cf_error_ok` (in `checks`) and their conjunction `reproduced`, true in all 2,376. 12 lines were written by a first call and 2,364 by the job; each sample has one line, and a reader that meets two lines for a sample keeps the last. No checksum (the extension is not one the list covers). Committed in `219623e` |
| `phase29/verify.jsonl` | 12 | the candidates of 12 samples spread over the two designs refitted from the saved fronts (`--part verify`) and compared with the run records: `seed_ok`, `n_mine`, `n_run`, `same_order`, `selected_ok`, `n_different`, `different`, `reproduced` (true in all 12) |
| `phase29/reports.jsonl` | 1 | one sample of a test of the optional part `--part S` (the S statistic of every candidate), which was not run; used by nothing |
| `phase30/draws_check.md` | | the check of the draws of the test of the distance rule (1,606 hashed seeds of its design and trial and 4,798 of Phases 26 and 27, all distinct; 3,212 and 15,491 derived seeds, all distinct; 1,584 distinct arrays of each kind, none in common with the 4,752 samples and fresh samples of Phases 26 and 27; the mean first-stage R² at each level), written by `phase30.py --part check` as the first step of the job |
| `phase30/exploratory.md` | | not evidence: the tables and the expectation functions of the phase on the samples the rule was chosen on (972 of Phase 26 and 216 of Phase 27), written by `phase30.py --part exploratory` from `phase29/candidates.jsonl` and committed with the specification (`299b481`) |
| `phase30/trial/` | 11 runs, 11 analysis rows, 11 candidate records | the trial of the code on seed index 1,990,530 (`--trial`), not evidence and never read by the analysis: `runs.jsonl`, `analysis.jsonl`, `candidates.jsonl`, `summary.md`, `expectations.md` and `draws_check.md`, committed with the specification (`299b481`); its fronts are not committed |
| `phase30/runs.jsonl`, `analysis.jsonl`, `candidates.jsonl`, `summary.md`, `expectations.md`, `search_cache/` | 792 (`runs.jsonl`, 22.7 MB); 792 (`analysis.jsonl`, 6.8 MB); 792 (`candidates.jsonl`, 34.7 MB); 792 files in `search_cache/` (3.5 MB) | the test of the distance rule on new samples: one run row and one analysis row per sample with the fields of Phase 26 (and `pi` in the weak cells), three searches per sample (the fronts in `search_cache/`, one file per sample), and one candidate record per sample with the fields of `phase29/candidates.jsonl.gz` and `phase` 30; `summary.md` (94 lines) and `expectations.md`, written by `phase30.py --part analysis`, compute S2, V2 and R2 from the candidate records with `symiv.selection2`. 0 run records with an error, 0 analysis records with an exception, 0 candidate records with an error; the checks of the candidate records hold in all 792. All seven expectations met. Committed in `448c1dc`; the search fronts have no checksum |
| `phase31/draws_check.md` | | the check of the draws of the test of the distance rule on heteroskedastic samples (444 hashed seeds of its design and trial and 6,404 of Phases 26, 27 and 30, all distinct; 888 and 18,703 derived seeds, all distinct; 432 distinct arrays of each kind, none in common with the 6,336 samples and fresh samples of Phases 26, 27 and 30; the mean first-stage R² and the mean slope of ln\|u\| on the standardised sum of the instruments), written by `phase31.py --part check` as the first step of the job |
| `phase31/exploratory.md` | | not evidence: the tables and the expectation functions of the phase on the 324 heteroskedastic samples of Phase 26, which had been read, written by `phase31.py --part exploratory` from `phase29/candidates.jsonl` and committed with the specification (`7da503e`) |
| `phase31/trial/` | 6 runs, 6 analysis rows, 6 candidate records | the trial of the code on seed index 1,990,531 (`--trial`), not evidence and never read by the analysis: `runs.jsonl`, `analysis.jsonl`, `candidates.jsonl`, `summary.md`, `expectations.md` and `draws_check.md`, committed with the specification (`7da503e`); its fronts are not committed |
| `phase31/runs.jsonl`, `analysis.jsonl`, `candidates.jsonl`, `summary.md`, `expectations.md`, `search_cache/` | 216 (`runs.jsonl`, 6.3 MB); 216 (`analysis.jsonl`, 1.8 MB); 216 (`candidates.jsonl`, 9.6 MB); 216 files in `search_cache/` (0.5 MB of content) | the test of the distance rule on new samples of the heteroskedastic cell: one run row and one analysis row per sample with the fields of Phase 26, three searches per sample (the fronts in `search_cache/`, one file per sample), and one candidate record per sample with the fields of `phase29/candidates.jsonl.gz` and `phase` 31; `summary.md` (63 lines) and `expectations.md`, written by `phase31.py --part analysis`, compute S2, V2 and R2 from the candidate records with `symiv.selection2`. 0 run records with an error, 0 analysis records with an exception, 0 candidate records with an error; the checks of the candidate records hold in all 216. Four of the five expectations met; H3, an expected failure of the rule, not met. Committed in `1b6c955`; the search fronts have no checksum |
| `phase32/records.jsonl` | 24 (0.8 MB) | post hoc, not specified in advance: one line per run of Phase 28 (share, sample) with the first step refitted here (`cf_info`), every candidate of P with its distance from it, the selection of P and that of the distance rule with their J, constants, score and distance, the verdict of the rule and its two conditions, the functionals of the two formulas and of the spline, the hold-out statistics on the halves, the checks (`reproduced` true in all 24) and `secs`; written by `phase32_enigh2_distance.py --part records`. 0 records with an error. Committed in `80fd69d` |
| `phase32/summary.md` | | post hoc: the report of the 24 records (265 lines; the checks, the selections and verdicts on all households and on the halves, the candidates of each run, the functionals, the hold-out), written by `--part report` from `records.jsonl` only. The distance verdict positive for 1 of 8 shares on all households and in 0 of 16 half-sample runs |
| `phase33/diag.jsonl` | 3,384 (19.2 MB) | exploratory, on used samples, not evidence: one line per sample with a candidate record in Phases 29, 30 and 31 (1,944 of Phase 26, 432 of Phase 27, 792 of Phase 30, 216 of Phase 31), drawn again from its seed: the diagnostics that do not use the law (`d_cs`, `J_cf`, `J_sv`, `LM_vz`, `W_vz`, `BP`, `BP_sv`), the errors of the spline, the sieve, the two extended control functions and the mean of spline and sieve (`err_cf`, `err_sv`, `err_x1`, `err_x2`, `err_avg`), the distance of every candidate from each of the three further estimates (`dist`), the checks against the candidate record (`sd_ok`, `err_ok` and `beta_ok` true in all 3,384) and `secs`; written by `phase33_explore.py --part diag`. Committed in `e825d0b` |
| `phase33/lm2.jsonl` | 3,384 (0.5 MB) | exploratory: the statistic `LM2` and its degrees of freedom `df2` for the same samples (`sd_ok` true in all), written by `--part lm2` |
| `phase33/nonpar.jsonl` | 756 (0.2 MB) | exploratory draws, not samples of any design: 108 for each of the seven forms `het0`, `het0.1`, `het0.25`, `het0.5`, `het0.75`, `even` and `sign` (27 laws, seed indices 0 to 3, n = 1,000, tag `phase33-explore`), each with the two test statistics and the errors of the spline, the sieve and the two extended control functions; first step only, no formula; written by `--part nonpar` |
| `phase33/exploratory.md` | | exploratory, not evidence: the report of `--part rules` (2,295 lines): the diagnostics by regime, group and d; the 21 rules at the constants chosen on the samples of even seed index, scored on the odd ones, with the three requirements; the candidates Q1, Q2, Q2', Q3 and Q4 at fixed constants on each half and by source; the first step alone on the exploratory draws; and every rule with every setting of its grid. One rule that chooses among the estimates then at hand meets the three requirements on the odd half (`flag+J`, at one setting of 36, not on the even half); those that meet them on both halves use the extended control function behind a test |
| `phase34/draws_check.md` | | the check of the draws of the test of the extended first step (5,373 hashed seeds of its design, trial and exploratory draws and 6,956 of Phases 26, 27, 30, 31 and 33, all distinct; 6,681 and 19,591 derived seeds, all distinct; 4,536 distinct arrays of each kind, none in common with the 7,686 earlier samples drawn again; the mean first-stage R² and, for each of the five forms, the dependence of the error on the instruments), written by `phase34.py --part check` as the first step of the job |
| `phase34/exploratory.md`, `exploratory_N.jsonl` | 810 (`exploratory_N.jsonl`, 0.4 MB) | not evidence: the tables and the expectation functions of the phase on 810 exploratory draws (first step only; the five forms, n = 500, 1,000, 2,000, the 27 laws, seed indices 0 and 1, tags `phase34-exploratory-<form>`) and on 1,080 used candidate records at n = 1,000 (540 heteroskedastic of Phases 26 and 31, 540 homoskedastic of Phases 26 and 30, with LM2 and x2 from the records of Phase 33), written by `phase34.py --part exploratory` and committed with the specification (`f22e4c1`); the values against which the thresholds were set. F7 has no value there |
| `phase34/trial/` | 15 first-step records, 6 runs, 6 analysis rows, 6 candidate records | the trial of the code on seed index 1,990,534 (`--trial`), not evidence and never read by the analysis: `partN.jsonl`, `runs.jsonl`, `analysis.jsonl`, `candidates.jsonl`, `summary.md`, `expectations.md` and `draws_check.md`, committed with the specification (`f22e4c1`); its fronts are not committed |
| `phase34/partN.jsonl` | 3,240 (1.7 MB) | Part N of the test, the first step alone: one line per sample (form, d, law, n, seed index, with the seed text and the work seed) with the basis of the first step, `lm2`, its degrees of freedom, p-value and `rejects`, the errors of the spline and of the extended control function (`err_cf`, `err_x2`), the check `first_step_reproduced` (true in all 3,240) and `secs`; written by `phase34.py --part runN`. 648 samples for each of the forms `hom`, `het25`, `het50`, `even` and `sign`; 0 records with an error. Committed in `4cc3444` |
| `phase34/runs.jsonl`, `analysis.jsonl`, `candidates.jsonl`, `summary.md`, `expectations.md`, `search_cache/` | 648 (`runs.jsonl`, 18.8 MB); 648 (`analysis.jsonl`, 5.5 MB); 648 (`candidates.jsonl`, 30.8 MB); 648 files in `search_cache/` (1.6 MB of content) | Part F of the test, the procedure P with its searches in the cells `het50`, `het25` and `hom` at n = 1,000 (216 samples each): one run row and one analysis row per sample with the fields of Phase 26, three searches per sample (the fronts in `search_cache/`, one file per sample), and one candidate record per sample with the fields of `phase29/candidates.jsonl.gz`, `phase` 34 and the field `ext` (`lm2`, `df`, `pvalue`, `rejects`, the extended control function `x2` with its errors, the distance of every candidate from it, the check `cf_ok` and `secs`); `summary.md` (209 lines) and `expectations.md`, written by `phase34.py --part analysis`, compute S2, V2 and R2 with `symiv.selection2` and R3 and Q4 with `symiv.extcf` from the candidate records, and the tables of Part N from `partN.jsonl`. 0 run records with an error, 0 analysis records with an exception, 0 candidate records with an error; the checks of the candidate records hold in all 648. All thirteen expectations met, of which F6 is a stated shortfall of the rule that occurred. Committed in `4cc3444`; the search fronts have no checksum |
| `phase35/check.jsonl` | 24 (8 KB) | post hoc, not specified in advance; structure only, no value of the test: one line per run of Phase 28 (share, sample) with the standard deviation of the two first-stage residuals (`residual_sd`: that of household size is 7.9e-15 to 1.1e-14 in the 24 runs), the basis of the first step (`cf_info`), and for the rule as tested (`frozen`) and for the adapted form (`adapted`) whether the first step of the run is reproduced and the degrees of freedom: `frozen` reproduces it in 0 of 24 runs, with 8 degrees of freedom of which 4 are product columns on rounding noise; `adapted` in 24 of 24, with 4. Written by `phase35_enigh2_extcf.py --part check`. Committed in `b7fcccd` |
| `phase35/null.jsonl` | 1,200 (1.2 MB) | post hoc: the calibration of the adapted test where the control-function condition holds. One line per draw: share (8), sample (`full`, 32,007 households in 9,003 sampling units, or `half1`, 16,087 in 4,501), scheme (`A`, `B`, `C`), draw (0 to 24), the seed, the (J, q) of the run, and under `main` (the first step cross-validated again) and `fixed` (the (J, q) of the run) the statistic `lm2` with its p-value and `rejects`, the p-values of the two Wald tests and of the wages-only statistic, which are not the rule, and the distances `d_x2_cf`, `d_cf_truth` and `d_x2_truth`; `oracle_lm2` (scheme C: the statistic with the true shock) and `secs`. 25 draws for each of the 48 combinations, so 200 per scheme and sample; 0 records with an error; 1,200 distinct seeds. Written by `--part null --workers 2` in one pass (§8). Committed in `b7fcccd`, before the application was computed |
| `phase35/toy.jsonl` | 320 (0.2 MB) | post hoc: the toy design in which the control-function condition holds exactly (one endogenous and one exogenous regressor, the generator of `tests/test_multi_exog.py`): one line per sample, n (1,000 or 3,000), the standard deviation of the structural noise (0.03, 0.06, 0.1, 0.3) and the seed (0 to 39), with the adapted statistic (`lm2`, `df` 4, `rejects`), that of the rule as tested (`frozen`, 8 degrees of freedom, four of its products on rounding noise), the standard deviation of the first-step residual and of the part of the shock that the first-stage sieve absorbs (`sd_residual`, `sd_shock_absorbed`) and, under `diag`, the adapted statistic with one thing changed (`true_v`, `ols_first_stage`, `J_plus_4`, `q_2`, `Jv_10`). 40 samples for each of the 8 cells. Written by `--part toy`. Committed in `b7fcccd` |
| `phase35/null.md` | | post hoc: the report of the calibration and of the toy design (116 lines): the reading rule, the design as run, the rejection rates of the two variants by scheme and sample, by share, the distances of x2 and of the spline from the truth, the toy design with its diagnosis, and the limits of the calibration. Written by `--part null` before its first draw and at its end, by `--part toy` and by `--part nullreport`, from `null.jsonl` and `toy.jsonl` only. Scheme A on all households: 0 of 200 rejections at 1e-4, 9.0% at a nominal 5%, x2 farther from the truth than the spline in 153 of 200. Committed in `b7fcccd` |
| `phase35/records.jsonl` | 24 (0.1 MB) | post hoc, not specified in advance, and in an adapted form: one line per run of Phase 28 (share, sample; `post_hoc` and `adapted` true in all) with the first step refitted from the work seed (`cf_info`), the adapted statistic `lm2` with `df` 4, `pvalue`, `rejects`, `lm2_over_n`, the two R² (`r2_cf`, `r2_x2`) and the coefficients of the products, the two Wald tests and the wages-only statistic under `not_the_rule`, the verdict V2 and the reports R2 and R3 (`formula`, `xcf` for x2, or `spline`) with the formula, the two selected formulas, the functionals of x2 at the median household and over the interior, the distances of x2 from the spline and from the formulas, for a half the hold-out statistics on the other half, the checks against the record of Phase 32 (`reproduced` true in all 24) and `secs`; written by `phase35_enigh2_extcf.py --part records --adapted`. 0 records with an error. Committed in `60f9909`, after the five files above |
| `phase35/summary.md` | | post hoc: the report of the 24 records (276 lines; the checks, the test and the reported estimate, the distances of x2 from the spline and the formulas, the functionals at the median household and over the interior, the hold-out, what is not comparable to the simulations), written by `--part report` from `records.jsonl` and, for the reading rule, `null.jsonl`. The adapted test rejects for 3 of 8 shares on all households and in 3 of 16 half-sample runs; on the other half x2 is rejected in 12 of 16 runs and the spline in 11 |
| `phase36/listfirst/pairs.jsonl` | 2,688 (0.7 MB) | exploratory, on used samples: one line per sample of groups A and B of Phases 26, 27, 30, 31 and 34 with the errors of the formula of P, of that of LT and of the best-scored candidate with the true form, computed again on the sample drawn again, the checks of those errors and of the standard deviation of the outcome against the record, and the distances between the three formulas; written by `phase36_listfirst.py --part pairs`. 0 records with an error. The files of Phase 36 have no checksum (above). This file and the seven after it are in commit `cce9fd4`, with `pairs.log`, `onereg.log` and `tables.log` |
| `phase36/listfirst/onereg.jsonl` | 3,084 (12.3 MB) | exploratory: one line per sample of Phases 17 (1,420), 18 (512) and 24 (1,152) with the candidates of the procedure of those evaluations at their saved constants, their errors and their distances from the first step of P and from the control-function baseline of those evaluations; written by `--part onereg`. 0 records with an error. The 160 samples of the grid `rep` of Phase 17 are in the file and not in the tables |
| `phase36/listfirst/rules.jsonl` | 1,306 (0.8 MB) | exploratory: one line per setting of the 34 families of rules and fallback (628 with the spline, 678 with the extended first step), with the objective, the two constraints and the counts on the even and on the odd half; written by `--part tables` |
| `phase36/listfirst/exploratory.md` | | exploratory: the report of the above (6,443 lines), with every family one by one; written by `--part tables` |
| `phase36/strength/samples.jsonl` | 4,032 (3.5 MB) | descriptive: one line per sample of Phases 26 (1,944), 27 (432), 30 (792), 31 (216) and 34 (648) with its first-stage statistics per regressor and the difference of the F on the basis from the record; written by `phase36_strength.py --part run`. 0 records with an error |
| `phase36/strength/cells.jsonl` | 64 (45 KB) | descriptive: the medians of the samples by level, d and n (19 rows) and by phase and cell (45 rows); written by `--part report` and read by `phase36_strength_table.py` |
| `phase36/strength/enigh.jsonl` | 3 (1.5 KB) | descriptive: the first stage of the application of Phase 28 on all households and on each half; written by `--part enigh` |
| `phase36/strength/strength.md` | | descriptive: the report of the three files above (103 lines); written by `--part report` |
| `phase36/inference/split.jsonl` | 168 (1.5 MB) | exploratory, on used samples: one line per sample (108 of group A, 27 of group B and 9 of group C of Phase 26, 24 of group A of Phase 27) with, for each direction of the split, the form selected, its estimates and both standard errors with two instrument sets, the J test on the estimation half, the same-sample estimates and the functionals of the law; written by `phase36_inference.py --part run --workers 2 --blocks 5`. 0 records with an error. This file and the five after it are in commit `ec53be8`, with `verify.log`; the logs of the run are in `phase36/inference/logs/`, which git ignores |
| `phase36/inference/verify.jsonl` | 1,000 (0.9 MB) | exploratory: one line per draw for five pairs of a law and a form (200 each; three true forms and two wrong ones), n = 1,000; written by `--part verify` |
| `phase36/inference/pseudo.jsonl` | 699 (0.2 MB) | exploratory: the value to which a selected wrong form converges, by sample, direction, candidate set and instrument set; written by `--part pseudo`. Four records have an error and are left out by the report |
| `phase36/inference/boot.jsonl` | 9 (5 KB) | exploratory: the bootstrap of the control-function spline (60 resamples) on nine samples of group A at n = 2,000; written by `--part boot` |
| `phase36/inference/flags.jsonl` | 168 (43 KB) | the flags of the true form of each sample checked again; written by `--part flags` |
| `phase36/inference/results.md` | | exploratory: the report of the five files above (669 lines); written by `--part report` |
| `phase36/pcf/pcf.jsonl.gz` | 3,024 (20 MB packed) | exploratory, on used samples: one line per sample with every candidate fitted beside the control spline (constants, RSS, errors, J), the selections and the true form; written by `phase36_pcf.py --part run --workers 2 --max-priority 3`. 0 records with an error |
| `phase36/pcf/lf.jsonl`, `phase36/pcf/lfg.jsonl` | 3,024 each (3.7 and 4.8 MB) | exploratory: the tests of the selected, the listed and the true form with the first-stage residuals taken as data, and with their estimation in the variance; written by `phase36_pcf_lf.py` and `phase36_pcf_lfg.py` |
| `phase36/pcf/exploratory.md`, `lf.md`, `lfg_size.txt` |  | exploratory: the reports of the three files above |
| `phase36/formula/formula.jsonl` | 864 (1.4 MB) | exploratory, on used samples: the one procedure with saved fronts, its formula, tests, delta-method intervals and errors; written by `phase36_formula.py`; `exploratory.md` is its report and `trial_full_library.jsonl` a test of the code |
| `phase36/inference/boot_pcf.jsonl.gz` | 456 (3.6 MB packed) | exploratory, on used samples: the intervals of 199 resamples with the form fixed and with the selection repeated; written by `phase36_pcf_boot.py --part run --indices 4`; `boot_pcf.md` is its report |
| `phase36/enigh/runs.jsonl` | 24 (0.2 MB) | post hoc: one line per share and sample with the selected formula, the tests of it, of the templates and of the five best candidates, the functionals and the hold-out; written by `phase36_enigh_formula.py`; `summary.md` is its report |
| `phase36/enigh/boot.jsonl`, `phase36/enigh/size.jsonl` | 8 each | post hoc: clustered bootstrap intervals with the distance of the formula from the first step, and the change of the share with one more member; written by `phase36_enigh_boot.py` and `phase36_enigh_size.py`; `boot.md` and `size.md` are their reports |
| `phase36/enigh/distance.jsonl` | 14 (5 KB) | post hoc: 8 lines `kind` = `distance` (per share on all households: whether the refitted formula is that of the record, the distance from the first step over the interior households centred and uncentred, the centred distance of `boot.jsonl`, the mean difference, the standard deviation of the first step), 3 `constants` (food away from home on all households and on each half: the four starts, the constants and residual sums of squares from each, the constants and standard errors of the record where the form was selected) and 3 `profile` (the minimum over the grid of the second constant and the rise of the residual sum of squares away from it); written by `phase36_enigh_distance.py`, with its report `distance.md` (43 lines) (commit `f63e47d`) |
| `phase36/enigh/constants_boot.jsonl` | 100 (10 KB) | post hoc: one line per resample of the sampling units with the two constants of the formula of food away from home, the residual sum of squares and whether the fit converged (all 100); written by `phase36_enigh_distance.py --part boot`, with its report `constants_boot.md` (8 lines) (commit `f63e47d`) |
| `phase36/enigh/check.jsonl` | 24 (70 KB) | post hoc: one line per share and sample with the tuning of the refitted first step and whether it is that of the record (in all 24), the check at it (J, degrees of freedom, p-value, and the p-value with the first stage taken as known), at the richer splines (`richer`), P's formula and J test, the column `F3`, Hansen's J of the sieve at two bases (`sieve`), the hold-out on the other half (halves only), the functionals of the sieve with their standard errors (all households only) and the seconds; 0 records with an error; written by `phase36_enigh_check.py`, with its report `check.md` (138 lines) (commits `6dc3c1a` and `847544e`) |
| `phase36/enigh/weights.jsonl` | 8 (5 KB) | post hoc: one line per share on all households with the tuning of the record, the elasticities at the median household and averaged over the interior households, unweighted and weighted, of the fit without weights and of the fit with the expansion factors, the spline of the record, the difference of the two fits with its standard error over the resamples (`boot`, 99) and the seconds, and for food away from home the elasticities of the reported formula; 0 records with an error; written by `phase36_enigh_weights.py --boot 99`, with its report `weights.md` (19 lines) (commit `8cab6a7`) |
| `phase37/laws_d1.json`, `laws_d2.json`, `laws_d3.json` | 332, 327 and 323 lines (8 KB each) | data of the evaluation, not results: the 18 laws of each number of regressors, with the seeds and the reasons for the rejected draws of their generator, written once by `phase37_laws.py --part draw` and committed before the specification (§5.4, step 31); the program refuses to overwrite them |
| `phase37/laws.json` | 873 lines (23 KB) | the 54 laws together (`phase37_laws.py --part merge`), read by `phase37.py` |
| `phase37/pilot/designs.jsonl`, `designs.md` | 144 (61 KB); 22 lines | exploratory, read before the expectations were written: F without searches in the designs `skew` and `hfs` on laws of Phase 26 with pilot seeds; written by `phase37_designs.py --part run` and `--part report`; no checksum |
| `phase37/trial/` | 12 runs, 12 analysis rows, 12 candidate records, 12 formula records, `expectations.md` (48 lines), `summary.md` (291 lines) | the trial of the code on seed index 1,990,537 (`--trial`), not evidence and never read by the analysis; no checksum |
| `phase37/draws_check.md` | 14 lines | the check of the draws of the evaluation (`--part check`), committed before the run (commit `797ea31`) |
| `phase37/runs.jsonl` | 995 lines = 971 samples + 24 error lines (28.1 MB) | one line per sample: the law, the design, the seed text and the work seed, the three searches with their times, the candidates of P and its sets; the 24 error lines are the 12 passes over the missing sample ($d$ = 1, law a4, `hfs`, seed index 2), two in each (§5.4, step 31) |
| `phase37/analysis.jsonl` | 971 (8.1 MB) | one line per sample: the estimates of P and of the earlier rules built on it (T, LT, ST), of the true form (oracle), of the sieve, the penalized sieve, kernel IV, the RKHS minimax estimator, the control-function spline and the log-linear and translog baselines, with their errors and times |
| `phase37/candidates.jsonl` | 971 (43.3 MB) | one line per sample: every candidate with its constants, the first step, the true form and the checks that the candidates were reproduced |
| `phase37/formula.jsonl` | 971 (3.7 MB) | one line per sample: F with its formula, the two tests, the delta-method interval and the errors; its bootstrap interval (`B`); L; the true form fitted the same way (`O`); the errors of the control-function spline and of the adaptive sieve |
| `phase37/search_cache/` | 971 files (4.2 MB) | the three search fronts of each sample, read by a rerun of `--part run` in place of the searches (§5.5); no checksum |
| `phase37/expectations.md`, `summary.md` | 48 and 409 lines | the ten expectations with their outcomes, and the report of the run (`--part analysis`), on the 971 samples |
| `phase37/posthoc.md` | 100 lines | post hoc, after the results had been read: every part of every expectation with an interval over laws, the recall of the true form, the size of the losses, the gap with the development samples (sections 1 to 4; commits `ffec2fa` and `78b71a4`), the ranges of the regressors by design, the median errors of every estimator in `hfs` (sections 5 and 6; commit `f63e47d`) and the strong failure of the development samples (section 7; commit `076628e`); written by `phase37_posthoc.py` |
| `phase37/snr.md` | 77 lines | post hoc, after the results had been read: the results by thirds of the signal-to-noise ratio of the law within each group, and by law, in the five designs where the condition holds; written by `phase37_snr.py` (commit `ebdac7c`) |
| `phase37/cfdev/checkn.jsonl` | 72 (37 KB) | development, post hoc: one line per law with one or two regressors (36) and design (`base`, `hfs`), each a new sample of n = 32,000: the tuning of the first step, K, the check and Hansen's J of the sieve at the cross-validated spline (`res.cv`) and at J raised two steps (`res.u2`, with `J2`) and the seconds; 2 lines are skipped samples whose outcome is not finite (law a4 with d = 1 and law b5 with d = 2, both in `hfs`); 0 records with an error; written by `phase37_checkn.py`, with its report `checkn.md` (37 lines) (commit `6dc3c1a`); no checksum |
| `phase37/cfdev/records.jsonl` | 971 (2.6 MB) | development, post hoc, after the results had been read: one line per sample with whether F refitted selects the formula of the record, the tuning of the first step, the errors of the spline and of the new estimators (the translog and Cobb–Douglas regressions with the control function, F with the templates only and its template with the verdict ignored, the average of the candidates by BIC, the formula that ignores the endogeneity, the extended first step), LM2, the intervals of the pairs bootstrap of the spline and the seconds by component; 0 records with an error; written by `phase37_cfdev.py --part run` (commit `8cab6a7`); no checksum |
| `phase37/cfdev/splinej.jsonl` | 971 (232 KB) | development, post hoc: one line per sample with the check of the condition at the spline (the statistic, its degrees of freedom and p-value, the same with the first stage taken as known, and the number of columns of the spline) and the seconds; 0 records with an error; written by `phase37_splinej.py` (commit `8cab6a7`); no checksum |
| `phase37/cfdev/splineci.jsonl` | 971 (1.2 MB) | development, post hoc: one line per sample with the tuning chosen by cross-validation and, for the spline one and two steps up the grid of its columns (`u1`, `u2`), the 95% percentile intervals of the elasticities at the median point and over the interior from 199 resamples, their hits of the truth and the errors of that spline, and the seconds; 0 records with an error; written by `phase37_splineci.py` (commit `4e84e44`); read by `phase37_cfdev_tables.py` for Table S26; no checksum |
| `phase37/cfdev/report.md` | 247 lines | development, post hoc: the report of the two files above joined to the 971 samples (sections 1 to 6: the median errors, the new baselines, LM2 and the J test at the spline, the candidate rules, the intervals, the relative errors of the elasticities); written by `phase37_cfdev.py --part report` (commit `8cab6a7`); no checksum |
| `phase37/sens/records.jsonl` | 324 (0.9 MB) | development, post hoc, after the results had been read: one line per sample of the cells `base1000` and `weak` with F refitted (`base`), F with the best 20 and 80 library forms (`lib20`, `lib80`, with `lib40_overlap`), F with the formulas of the fronts of at most 10 nodes (`size10`), the bootstrap with the selection repeated among 3, 5 and 10 forms (`top3`, `top5`, `top10`) and the seconds; 0 records with an error; written by `phase37_sens.py --part run`, with its report `sens/report.md` (42 lines); no checksum |
| `phase37/seeds/sim.jsonl` | 108 (151 KB) | development, post hoc: one line per sample (the 54 of `base1000` with seed index 0) and run (1, 2) with the seeds of the three searches, the selected formula, its form, its verdict, its errors and elasticities, the number of candidates and the seconds; run 0 is the record of the evaluation; 0 records with an error; written by `phase37_seeds.py --part sim`; no checksum |
| `phase37/seeds/app.jsonl` | 16 (9 KB) | development, post hoc: one line per budget share (8, all households) and run (1, 2) with the seeds of the searches, the selected formula, its form, its number of constants, BIC, the p-values of the two tests, the verdict, the elasticities and the seconds; run 0 is the record of `phase36/enigh/runs.jsonl`; 0 records with an error; written by `phase37_seeds.py --part app`; no checksum |
| `phase37/seeds/cache/` | 124 files (0.6 MB) | the fronts of the searches of the two files above, one file per unit and run (108 of the simulated samples, 16 of the application) |
| `phase37/seeds/report.md` | 44 lines | development, post hoc: the three runs compared by group of laws, and the eight shares in each run; written by `phase37_seeds.py --part report`; no checksum |
| `phase37/new_curve_n.png`, `new_curve_d.png` | (71 and 89 KB) | copies of Figures 1 and 2 of the paper, written by `phase37_figures.py` with the PDFs in `paper/figures/` |
| `phase38/laws_d1.json`, `laws_d2.json`, `laws_d3.json` | 334, 326 and 325 lines (8 KB each) | data of Phase 38, not results: the 24 laws of each number of regressors (six in each of the groups A, B, C and N), with the seeds, the outcomes of the draws and the seconds; written by `phase38_laws.py --part draw` (commit `8b5b005`) |
| `phase38/laws.json` | 1,175 lines (30 KB) | the 72 laws together (`phase38_laws.py --part merge`), read by `phase38.py` |
| `phase38/logs/laws_d1_first.log` | 919 lines | the log of the first run of the generator of the laws for one regressor, which was stopped (the docstring of `phase38_laws.py`); no checksum |
| `phase38/trial/` | 12 runs, 12 analysis rows, 12 candidate records, 12 formula records, 12 records of the further computations (`extras.jsonl`), 5 records of the split (`split.jsonl`), `expectations.md`, `summary.md` | the trial of the code on seed index 1,990,538 (`--trial`), not evidence and never read by the analysis; no checksum |
| `phase38/draws_check.md` | 13 lines | the check of the draws of the second evaluation (`--part check`) |
| `phase38/runs.jsonl` | 792 (23.0 MB) | one line per sample, as in `phase37/runs.jsonl`: the law, the design, the seed text and the work seed, the three searches with their times, the candidates of P and its sets; no error line |
| `phase38/analysis.jsonl` | 792 (6.6 MB) | one line per sample, as in `phase37/analysis.jsonl`: the estimates of P and of the rules built on it, of the true form, of the sieves, kernel IV, the RKHS minimax estimator, the control-function spline and the log-linear and translog baselines, with their errors and times |
| `phase38/candidates.jsonl` | 792 (35.7 MB) | one line per sample: every candidate with its constants, the first step, the true form and the checks that the candidates were reproduced |
| `phase38/formula.jsonl` | 792 (3.0 MB) | one line per sample: F with its formula, the two tests and the errors; its bootstrap interval; L; the true form fitted the same way; the errors of the control-function spline and of the adaptive sieve |
| `phase38/extras.jsonl` | 815 lines = 791 samples + 24 error lines (3.9 MB) | one line per sample with the further computations: those of the development of Phase 37 (the regressions with the control function, the templates alone, the average of the candidates by BIC, the formula that ignores the endogeneity, LM2 and the extended first step, the bootstrap of the spline), the check of the condition (`sj`), the intervals of the spline with less smoothing (`ci`), F with a penalty on the structure (`mdl`) and the intervals of F at the quartile points (`quart`), with the seconds by component; the 24 error lines are the 12 passes over the sample without this record (d = 2, law a4, `hfs5`, seed index 0), two in each (§5.4, step 32) |
| `phase38/split.jsonl` | 288 (0.5 MB) | one line per sample of the cells `base` and `noisy`: the procedure with the sample split in two (H) with its bootstrap interval, the errors of the spline on the half, the number of candidates and the seconds of its three searches; no error line |
| `phase38/search_cache/` | 1,080 files (2.8 MB) | the three search fronts of each sample (792 files) and those of the first half of each split sample (288 files, `*_split.jsonl`), read by a rerun of `--part run` in place of the searches (§5.5); no checksum |
| `phase38/expectations.md`, `summary.md` | 74 and 325 lines | the fourteen expectations with their parts and outcomes, and the report of the run (`--part analysis`), on the 791 samples |
| `phase38/logs/` (other files) | 15 files | the logs of the job: `run.log` (839 lines: one per sample of the first pass with the seconds elapsed, and the error lines of the 12 passes), `check.log`, `analysis.log`, `chain_start.txt` (the time at which the job started and at which each pass ended), `chain_failed.txt`, and those of the trial and of the draw of the laws; the times of §3.3 come from them; no checksum |
| `phase39/runs.jsonl` | 21 (0.1 MB) | one line per unit on a whole sample or group: the sample, the share and the rows, the first-stage statistic, the selected formula with its two tests, the check, the GMM selection and its J test, the verdict of F3, the elasticity at the median by the formula (delta method and bootstrap), the spline (with the interval of the spline with less smoothing) and the GMM selection, the share and the elasticity at the quartiles, the two textbook forms and the five candidates with the smallest BIC, with the seconds; no error line |
| `phase39/splits.jsonl` | 15 (0.2 MB) | one line per split of a sample in two halves: for each half the same record as a unit without the bootstraps, the Anderson–Rubin statistic of its reported estimate on the other half with its critical value, and the split procedure H in both directions with its interval; no error line |
| `phase39/search_cache/` | 51 files (0.1 MB) | the three search fronts of each unit (21 files) and of each half of each split (30 files), 153 searches, read by a rerun of `--part run` in place of the searches (§5.4, step 33); no checksum |
| `phase39/expectations.md`, `summary.md` | 13 and 142 lines | the seven expectations with their results and outcomes, and the report of the run (`--part analysis`): the units, the elasticity at the median, the quartiles, the textbook forms and the splits |
| `phase39/logs/` | 5 files | the logs of the job: `count.log`, `run.log` (38 lines: one per unit with the seconds elapsed), `analysis.log`, `chain_start.txt` and `chain_done.txt`; the times of §3.3 come from them; no checksum |
| `phase39/trial/` | `runs.jsonl` and `splits.jsonl`, 1 line each; `expectations.md`, `summary.md` | the trial of the code of Phase 39 on its development sample (`--part trial`): one unit on all rows and one split; not evidence, and not part of the design; no checksum |
| `phase39/shape.md` | 70 lines | post hoc: the shape of the 51 selected formulas of Phase 39 (`phase39_shape.py`) |
| `phase37/figures_se.md` | 47 lines | post hoc: the standard errors of the medians of the two figures of Phase 37 (`phase37_figures_se.py`) |
| `phase40/dev/records_37.jsonl`, `records_38.jsonl` | 971 and 792 lines (21 MB with `pooled.jsonl`) | development, post hoc: one line per sample of Phases 37 and 38 with every variant of what could be reported, the rivals, the intervals and the two tests at the true form. Table 5 of the paper reads them |
| `phase40/dev/pooled.jsonl` | 54 lines | development, post hoc: the 54 samples of `phase37/seeds/` with the nine fronts of three runs pooled |
| `phase40/dev/report.md`, `logs/` | 1,471 lines; 6 files | the report of `phase40_dev.py --part report` and the logs of the job |
| `phase40/dev/region_se.md` | 112 lines | written after the results had been read: for the ratios of median errors and the coverage rates that Section 8 of the paper quotes, the number of laws behind each and a bootstrap over laws (`phase40_region_se.py`) |
| `phase42/mc.jsonl` | 3,660 lines (79 MB) | the Monte Carlo of Phase 42, specified in advance: one line per replication with the cell, the seeds, the truth at the points of evaluation, the first step, every estimator without the searches and, on the replications that have them, with the searches (errors, values, tests, how many forms pass), and on the replications with intervals the bootstrap intervals of the procedure and of the rivals |
| `phase42/sens.jsonl`, `b399.jsonl` | 300 (1.8 MB); 60 (0.5 MB) | the units on the constants of the procedure (three and ten forms, the levels 1% and 10%, the offsets of the richer basis, the columns of the control spline, five starts), 100 replications of one cell each; the replications of one cell with 399 resamples beside 99 |
| `phase42/app.jsonl` | 67 lines, 11 of them records (0.3 MB) | the applications of Phase 42: the three Engel samples and the eight shares of the survey, one record per unit with every estimator at the points of evaluation, the tests, the check, the intervals and the shape of the average; the other 56 lines are the error records of the first attempts on the seven shares (two attempts a share in each of four passes), kept as written |
| `phase42/report.md`, `expectations.md`, `facts.md` | 677, 30 and 151 lines | the report of `phase42.py --part report`, every cell; the 18 and 5 expectations scored by `phase42_expect.py`; every number that the text of the paper quotes, written by `phase42_tables.py` |
| `phase42/app_cache/`, `logs/` | 8 files; 8 files | the fronts of the searches on the eight shares of the survey, read by a rerun in place of the searches; the logs of the two jobs; no checksum |
| `phase42/calibration.json`, `trial/` | the truths fitted to the survey; trial records | the calibration committed with the specification of Phase 42, an input of its run, and trials outside the design; not results; no checksum |
| `phase43/scope.md`, `scope_numbers.json`, `scope_smoke.jsonl` | a note and its numbers | scoping only (README §11, Phase 43): plant-level production data as a test bed, not pursued; nothing of it is in the paper; no checksum |
| `phase44/mc.jsonl.gz` | 4,000 lines (46 MB; 175 MB unpacked) | the Monte Carlo of Phase 44, specified in advance: one line per replication with the cell, the seeds, the truth at the points of evaluation, the first step, and every estimator in the arms with and without the searches (errors, values, tests, degrees and weights chosen, how many forms pass) with the bootstrap intervals. The gzip copy of `phase44/mc.jsonl`, which git ignores (§5.4, step 37) |
| `phase44/survey.jsonl`, `ctrl.jsonl`, `b399.jsonl`, `size.jsonl` | 500 (23 MB); 400 (29 MB); 500 (28 MB); 12,000 (13 MB) | the samples drawn from the survey itself, by household and by sampling unit; the control function outside the control spline with 3 to 8 control columns; the replications with 399 resamples and the first 99 and 199 of them; the two tests and the checks at fixed true forms at 2,000, 8,000 and 32,000 households |
| `phase44/app.jsonl` | 11 lines (0.1 MB) | the applications again: the eight shares of the survey and the three Engel samples, with the test of the sieve's moments beside the check, the post-lasso and the polynomial with intervals from 199 resamples, and the estimate and interval of the procedure copied from `phase42/app.jsonl` |
| `phase44/report.md`, `expectations.md`, `facts.md` | three reports | the report of `phase44.py --part report`, every cell; the expectations H1 to H13 scored by `phase44_expect.py`; every number that the text of the paper quotes, with the tables, written by `phase44_tables.py` |
| `phase44/p44_ratio.png`, `p44_cover.png`, `p44_ratio_n.png` | three figures | copies of the figures of `paper/figures/p44_*.pdf`, written by `phase44_tables.py` |
| `phase44/calibration.json`, `calibration.md`, `trial/`, `logs/` | the truths fitted to the survey and their description; trial records; the logs of the job | the calibration committed with the specification of Phase 44, an input of its run, trials outside the design, and the logs (`run.log` has the time of every unit); not results; no checksum |
| `phase45/app.jsonl` | 9 lines | the application of Phase 45, specified in advance: one record per unit with every estimator of the bias at the three points of evaluation, the tests of the forms, the check, the intervals and the interval of the paired difference |
| `phase45/facts.md` | 86 lines | the numbers of the paper's Section 7.2 and of its supplement, written by `phase45_tables.py` from `app.jsonl` |
| `phase45/report.md`, `expectations.md` | two reports | the report of `phase45.py --part report`; the decision rule and the expectations X1 to X3 scored by `phase45_expect.py` |
| `phase45/ckpt/`, `search_cache/`, `logs/`, `trial/` | checkpoints of the resamples; the fronts of the searches; the logs of the job; trials on the 2022 wave | read by a rerun in place of the resamples and of the searches (remove `ckpt/` for a rerun from scratch); the trials precede the specification; not results; no checksum |
| `phase40/size/records.jsonl` | 3,208 lines (14 MB) | one line per chunk of replications of a cell: the statistics and p-values of the tests, the check and the intervals |
| `phase40/size/report.md`, `logs/` | 282 lines; 5 files | the report of `phase40_size.py --part report`, every cell, and the logs of the job |
| `phase41/trial/` | `mc.jsonl` (7 lines), `app.jsonl`, `report.md`, `calibration.md` | trials of the code of Phase 41 outside its design, and the calibration of the truths on the three samples; not evidence; no checksum |
| `phase41/mc.jsonl.gz` | 9,600 lines (20 MB; 121 MB unpacked) | the Monte Carlo of Phase 41, specified in advance: one line per replication with the cell, the seeds, the truth at the points of evaluation, the first step, every estimator in the arms without and with the searches (errors, values, tests, how many forms pass) and, on the first 120 replications of a cell, the bootstrap intervals. The gzip copy of `phase41/mc.jsonl`, which git ignores; `experiments/phase41/README.md` says how to restore it |
| `phase41/app.jsonl` | 15 (0.5 MB) | the application of Phase 41: one line per unit (three samples; expenditure over its median, over its mean, in the units of the file and in those over ten; the median units with a covariate) with every estimator at the quartiles, the tests, the check and the intervals |
| `phase41/report.md`, `expectations.md` | 1,003 and 77 lines | the report of `phase41.py --part report`, every cell, and the 18 expectations scored by `phase41_expect.py` |
| `phase41/shape.jsonl`, `shape.md` | 15 (7.6 MB); 114 lines | not part of the specification: each unit of the application fitted again from the saved fronts, with the average, its member forms and weights, the textbook forms and the splines at every household between the 1st and the 99th percentile (`phase41_shape.py`) |
| `phase41/app_cache/` | 15 files | the fronts of the searches of the application, read by a rerun of `--part app` and by `phase41_shape.py` in place of the searches; no checksum |
| `phase41/logs/` | 6 files | the logs of the job: `count.log`, `app.log`, `run.log`, `report.log`, `chain_start.txt` and `chain_done.txt`; the times of §3.3 come from them; no checksum |
| `phase41/README.md` | 7 lines | how to restore `mc.jsonl`; not a result: `clear_results.py` leaves it and the checksums do not list it |
| `phase28/smoke/`, `phase28/smoke2/` | 3 runs and 2 analysis rows each | the two smoke tests on 3,000 households for food at home (`--rows 3000`), with their summaries and fronts (3 files each); the first with per-capita expenditure in hundreds of pesos, by an earlier version of the script whose records have no `theta`; tests of the code, not evidence, and not read by the analysis |

**The names of the verdicts in the records.** The run records of Phases 12 to 17 (`diagnostic.verdict` in
`phase12/arms.jsonl`, `phase14/arms.jsonl`, `phase15/arms.jsonl`, `phase16/arms.jsonl` and `phase17/arms.jsonl`; `verdict`, `verdict_trimmed`, `verdict_untrimmed`, `verdict_method`,
`verdict_fullset` and `verdict_guarded` in the files of Phase 13; `verdict` in `phase14/analysis.jsonl`, in
`phase15/analysis.jsonl` and `exploration.jsonl`, in `phase15/enigh_check.json`, in `phase16/analysis.jsonl` and in `phase17/analysis.jsonl`,
`sensitivity.jsonl` and `enigh_use.json`; the reports inside `sets` of `phase18/arms.jsonl` and `analysis.jsonl`; the verdict fields of the records of Phases 19 to 22; the reports inside `sets` of `phase24/arms.jsonl` and `analysis.jsonl`; the reports inside `sets` of `phase28/runs.jsonl`, the records and trial records of Phases 26, 27, 30, 31 and 34, and the field `verdict` of the candidate records of Phases 29, 30, 31 and 34)
name the verdicts of the report as the code does: `identified`, `weakly identified` and `rejected`. The record, README
§12.11 to §12.25 and the summaries of Phases 12 to 24 call them concordant, discordant and rejected, in
that order (the summaries of Phases 26 to 28 keep the names of the code; the summaries of Phases 30, 31 and 34 report the verdict V2 of `symiv.selection2`, which is positive or not and is not a field of the records: it is computed from the candidates): `identified` is concordant and `weakly identified` is discordant. `phase20/rank.jsonl` has one more
value, not testable, which the rank safeguard gives when the test has no degrees of freedom.

Not in the package: `data/` (§2), `experiments/phase4/logs/`, `experiments/phase8/logs/`, `experiments/phase9/logs/`, `experiments/phase10/logs/`, `experiments/phase11/logs/`, `experiments/phase18/logs/`, `experiments/phase19/logs/`, `experiments/phase20/logs/`, `experiments/phase21/logs/`, `experiments/phase24/logs/`, `experiments/phase26/logs/`, `experiments/phase27/logs/`, `experiments/phase28/logs/`, `experiments/phase29/logs/`, `experiments/phase30/logs/`, `experiments/phase31/logs/`, `experiments/phase34/logs/`, the `logs/` folders of `experiments/phase36/pcf/`, `formula/`, `inference/` and `enigh/`, `experiments/phase37/logs/`, `experiments/phase37/cfdev/logs/`, `experiments/phase29/candidates.jsonl` (the plain file; its gzip copy is committed), `experiments/phase30/trial/search_cache/`, `experiments/phase31/trial/search_cache/`, `experiments/phase34/trial/search_cache/`, `experiments/phase37/trial/search_cache/`, `experiments/phase38/trial/search_cache/`, `experiments/phase39/trial/search_cache/`, the `logs/` folders of the smoke tests of Phase 28 and `logs/` at the repository root (job logs; the timings of §3.3 come from them and from the `secs` fields of the records),
`outputs/` (PySR's hall-of-fame files, which it writes during a search; safe to delete).

---

## 8. Known issues and troubleshooting

- **Julia install fails with `GitError … could not find repository at …\.julia\registries\General`.** The user-wide
  Julia registry is corrupt. Move that folder outside `registries/` (Julia reads every folder inside it) and rerun
  `python -c "import pysr"`; a fresh registry is downloaded.
- **`pysr` cannot be imported.** Check that the virtual environment's interpreter is the one running
  (`.venv\Scripts\python.exe`); a system Python without the `search` extra fails at `import pysr`.
- **pytest shows no Julia crash traces.** `pyproject.toml` disables pytest's faulthandler on purpose: Julia raises
  access violations at garbage-collection safepoints, which the faulthandler would print as crashes.
- **Long jobs and closed terminals.** A search grid runs for hours. On Windows start it detached (§5.4); on POSIX use
  `nohup`. Every script resumes where it stopped.
- **A step does nothing.** Its output file already holds every run (§4.2). Use `--recompute` where it exists, or move
  the file aside, or `replication/clear_results.py`.
- **Phase 44 computes its Monte Carlo again, or its report and tables find no records.** The plain file
  `experiments/phase44/mc.jsonl` is not in the repository (it is above the size limit of the host); restore it from
  `mc.jsonl.gz` first (§5.4, step 37). The same holds for `experiments/phase41/mc.jsonl` (step 35).
- **The applications of Phase 44 are written twice.** A run of `phase44.py --part run` started again during or after
  its last block computes the 11 units of the applications again, because the program writes the number of rows of
  the sample into the field by which a unit is recognised as done. The two records of a unit hold the same numbers;
  `phase44_tables.py` keeps the last and `--part report` lists both. The program is the specification and is kept
  as committed.
- **`phase44_tables.py` refuses to read the records.** It reads the records of the design only if
  `experiments/phase44/logs/chain_done.txt` exists, the file that the job chain writes at its end; pass `--partial`
  in a rerun that does not go through the job chain.
- **`fetch_waves.py` cannot read the price indices.** They come from the export of INEGI's price-index application,
  whose address and series numbers are not documented and may change; the script names the address that failed.
  INEGI's documented API gives the same series with a personal token, which the script does not use.
- **Row order.** Analysis files written by several workers list rows in completion order; compare them sorted (§5.5).
- **Line endings of the result files.** On the original Windows machine 192 of the 202 text result files
  (`*.jsonl`, `*.json`, `*.md`) have CRLF endings, those that git's conversion (`core.autocrlf=true`, the default of
  Git for Windows) gives on checkout; 7 have LF endings (`phase11/calibrated-B.jsonl` and the six
  `phase12/apps_*.jsonl`), and 3 have both: in `phase9/analysis.jsonl` and `phase11/arms.jsonl` the 180 records of
  the shifted log and the exponential saturation that the corrected recovery check rewrote end in CRLF and the other
  1,380 in LF, and in `phase11/calibrated-A.jsonl` 3 of the 1,500 records end in CRLF. Git stores all of them with LF
  endings. The checksums are taken with LF endings (§7), so `replication/verify_checksums.py` checks any copy; a
  plain `sha256sum -c` agrees with it on a copy with LF endings and fails on the text files of a Windows clone with
  CRLF endings, whose content is the same.
- **Phases 2 and 3 use another selection rule than the rest.** Their scripts pin the rule they were run with
  (`OLD_RULE`: two-step statistic, BIC, no structure term), so their tables are not comparable cell by cell with
  those of README §12.3 on; README §12.7 compares the two statistics on identical candidates.
- **The np tarball URL returns 404.** A newer np has reached CRAN and 0.70-5 moved to the archive; `fetch_data.py`
  tries the archive URL automatically. If the archive copy is also gone, pass `--np-version` with the current version.
- **The Mastering 'Metrics URL has moved.** Download `ak91.dta` from the book's data page and place it in `data/`;
  the checksum in §2 confirms it is the same file.
- **NumPy other than 2.5.3.** Simulated samples may differ in the last bits if NumPy changed a `Generator` method;
  the recovery rates are unaffected in distribution, and the deterministic anchors of §5.7 move only in their last
  digits.
- **`phase15.py --part run` does not return after its last run.** One worker of the pool did not stop on the
  original run; every record is on disk by then (§5.4, step 11). `phase16.py` and `phase17.py` stop their workers
  themselves and are not affected.
- **The laws of a seed share their draws, in all six evaluations.** `symiv.dgp.simulate` seeds its generator with
  the run's seed and draws the instrument, the first-stage shock and the structural shock before the law enters, so
  two runs with the same design, parameters, sample size and seed have the same instrument, the same regressor and
  the same structural error whatever the law. The runs of an evaluation are therefore not independent across laws:
  the number of independent draws is of the order of the number of seeds, 20, 10, 8, 6, 5 and 4 in Phases 12, 14,
  15, 16, 17 and 18. `phase18/byseed.md` counts, from the keys of the records, the distinct draws of the shocks: 40
  in the 748 samples of Phase 12, 18 in the 708 of Phase 14, 8 in the 512 of Phase 15, 12 in the 384 of Phase 16,
  15 in the 1,420 of Phase 17 and 8 in the 512 of Phase 18, where the first-stage F takes 8 distinct values. The
  intervals of the summaries (Wilson intervals over runs, bootstraps over laws) do not account for this. The same
  file gives the three primary outcomes of Phase 18 for each of its four seeds. A replication that wants
  independent draws across laws has to change the seeds of the design, which the committed scripts do not do.
- **Two of the three primary expectations of the sixth evaluation failed, and four secondary ones cannot be
  decided.** P2 (43 of 56 positive verdicts outside the class within 0.2 sd, 76.8%, where 80% was expected) and P3
  (the fallback rule against the penalized sieve) failed; S6 failed. The wording of S1, S2, S5 and S9 in the
  docstring of `phase18.py` admits more than one reading (the laws pooled or each law; the test of the form with or
  without the bound on the number of constants; all laws or the laws outside the class, each cell or the cells
  pooled; which formula of a stable run is scored), and the readings disagree. `phase18_expectations.py` scores
  every reading and reports "not decidable" for those four; it does not choose one. The wording was committed
  before the data and was not changed.
- **`phase18/summary.md` was written twice.** `experiments/phase18/logs/report.log` (not in the repository) records
  "1807 lines written"; the committed file has 1,850 lines. The second invocation of `--part report` was not
  logged, and what was added between the two is not recorded. `phase18/expectations.md` compares 159 numbers with
  the committed summary and finds them equal.
- **The reduced-form check as coded has a numerical defect; a stable version is reported next to it.**
  `symiv.reduced_form.control_function_deviation` projects on a nuisance matrix that holds rounding-error
  directions of the finite-difference gradient, so the deviation that the amended verdict compares with 0.10 moves
  with the rounding. The code is deterministic: `phase22_stable.py` reproduces every saved deviation exactly
  (largest difference 0 in each of its eleven groups). `symiv.reduced_form_stable` computes the same quantity
  without those directions; it differs from the saved deviation by more than 0.01 in 25 of the 512 runs of Phase
  15, 4 of the 384 of Phase 16 and 58 of the 1,420 of Phase 17 (largest differences 0.16, 0.04 and 0.31), and the
  amended verdict changes in 1, 1 and 4 of those runs, in 1 of the 1,396 runs of the exploration on which the
  threshold was chosen, in 11 of the 2,560 of the sensitivity study, in 26 of the 3,552 selections of the templates
  alone, in no application, and in one sample of Phase 18 for the final procedure. The records, the summaries and
  the counts of the record are those of the check as coded; `src/symiv/reduced_form.py` was left unchanged so that
  they can be recomputed; `phase22_checks/stable.md` and the section on the stable version of
  `phase18/expectations.md` give the counts both ways. No expectation of any evaluation changes its outcome.
- **A second reported defect was not reproduced.** The exception branch of `symiv.identification.ar_statistic`
  calls a pseudo-inverse. In the cases recomputed by `phase22_checks/defect_b_ar_pinv.py` (22 unguarded reports of
  Phase 13, 32 blocks of the size study and 16 runs of Phase 17) the branch was reached 2,546 times in the reports
  of Phase 13, never on a non-finite matrix, and every recomputed value equals the saved one; the code was left
  unchanged. The 16 runs of Phase 17 are those reached before the time budget of the step, not a designed sample,
  and the docstring of the script says 24 runs of Phase 13 where the file has 22.
- **The search behind the statistic of the report does not always reach the minimum.** On 216 runs of Phase 17, a
  larger search over the constants finds a value of the S statistic lower by more than 0.1 for 885 of 4,035 forms
  (22%); 21 forms enter the screened set and none leaves, the verdict changes in 6 of 215 runs, and the positive
  verdicts are right in 87 of 125 runs before and 87 of 124 after (`phase19/audit.md`). The records of every
  evaluation are those of the search as coded (4 starts). One of the 216 saved reports was not reproduced by the
  audit.
- **The tests of the textbook forms in the applications are not the guarded statistic of the report.** The S tests
  of the fixed forms (the Working–Leser line and the quadratic on the Engel curves, the textbook demand forms on
  orange juice) are computed by `s_statistic` without the winsorized weight: `experiments/phase6_engel.py` (line
  136) passes the envelope and no cap, and `experiments/phase10_oj.py` (lines 199 and 227) and
  `experiments/phase11_oj.py` (line 116) pass neither guard. The report of the selected formula and its screened
  set use both guards. The record's applications sections say so.
- **Ranges over accepted constants are inner approximations.** `symiv.envelope` finds the ends of the range of a
  functional over the constants that the statistic accepts by a multistart search; the true range is at least as
  wide. This applies to `phase19/fullset.md`, to the rows `env` and `envp` of `phase20/uncertainty.md` and to the
  tables of the record made from them.
- **The units arm stops at the bound on the constants.** With x and y multiplied by 100 the selected formula has a
  constant at the bound of 10 in 72 of the 128 runs (`phase18/expectations.md`); the bound is in the units of the
  data and was not rescaled.
- **Budgets of the Phase 22 scripts.** `phase22_stable.py --part run` and the scripts of `phase22_checks/` stop
  after 480 or 420 seconds by default and are meant to be launched again; one invocation with the defaults leaves
  the records incomplete. The chain passes a budget that is not reached. The docstring of
  `defect_a_cf_deviation.py` (line 7) names its output `defect_a_rows.jsonl`; the script writes
  `defect_a_rows_v2.jsonl` (line 49), which is the committed file and the one `phase22_stable.py` reads.
- **`--only` in two steps of Phase 20.** The committed `weighted.jsonl` and `exclusion_quad.jsonl` hold fewer units
  than the scripts compute without `--only` (§5.4, step 16); the commands of this guide pass the arguments that
  give the committed units. `weighted.jsonl` and `uncertainty.jsonl` also hold seven trial units with fewer
  bootstrap replications, which no command of this guide produces and no summary uses.
- **The logs of Phase 20 predate its committed records in part.** `experiments/phase20/logs/chain_domain.log` (not
  in the repository) reports 292 formulas, and the committed `domain.jsonl` has 420: the domain check was run again
  after the other steps without a log. `rank.md` prints a total of 24.5 minutes; the `seconds` fields of
  `rank.jsonl` sum to 1,498 s (25.0 minutes).
- **`phase21_reanalysis.py --part check` fails after a rerun of the searches.** It asserts the counts of the
  committed records (§5.5). **`phase21_chronology.py` needs logs that are not in the repository** (§5.4, step 17); for the first
  evaluation it estimates the start of the searches from the modification time of `logs/phase12-search.log`.
  Its sections 3 to 5 classify the numbers of the abstract and of the introduction as they were when its file was
  committed (`013d67b`, 2026-12-09); both were rewritten afterwards with the sixth evaluation (`40e9635`), and the
  script was not run again. The record supplement does not print those sections.
- **`phase21/summary.md` has no section 6**: its sections are numbered 1 to 5 and 7.
- **The evaluations with several regressors (Phases 26 and 27): what the code does where its documentation differs.**
  (1) The pilot weight of every sample is computed by `symiv.gmm.pilot_weight` with its default seed 0 for the folds
  of its sieve, not with the derived seed of the sample, although the docstring of `phase26.py` says that the folds
  of a sample use that seed. The folds are therefore the same permutation for every sample of a given size; the
  samples are independent draws and the computation is deterministic. (2) The docstring of
  `symiv.baselines.multi.fit_control_function` gives the spline in each first-stage residual 5 columns; the code
  (`SplineTransformer` with 3 knots, degree 3 and no bias column) gives 4, and its column budget counts 4. (3) For
  d = 1 the verdict of the procedure uses the stable version of the reduced-form check (`symiv.reduced_form_stable`),
  as the specification says, while the counts of the earlier evaluations use the version as coded; the two differ in
  a few runs (the bullet on the check above). (4) The library is ranked on at most 1,000 rows of the sample, drawn at
  random, so at n = 2,000 and 4,000 the ranking uses part of the sample; the GMM refit of the 40 kept forms uses all
  of it. (5) In the records, `loglin` names both a law of group B (the log of a linear aggregate, field `law`) and a
  baseline (2SLS of y on an intercept and the log regressors, the Cobb–Douglas 2SLS of the record, key of `est`).
  (6) `phase27.py` runs the procedure and the analysis of `phase26.py` by replacing, at start-up, the functions of
  that module that define the samples (`configure`); this happens only when `phase27.py` is the main program or one
  of its worker processes, so importing it from another script changes nothing. Its check of the draws was run before
  its specification was committed (the docstring says so); the check draws the samples and compares them, with no
  search and no estimate. (7) `symiv.library_compose` drops a form when its expression, simplified by SymPy at the
  placeholder constants, equals that of another form; it compares expressions, not families of functions. Of the 73
  forms for d = 1, six have the family of another form (`comp(pow,pow)`, `comp(exp,log)`, `comp(pow,spow)`,
  `comp(exp,slog)`, `prod(lin,pow)`, and `prod(sat,spow)`, whose two placeholder shifts are both 1.5, so that SymPy
  merges them and the form has one constant fewer than written and the family of `prod(lin,spow)`); they are
  refitted as separate candidates. Forms of d = 2 and 3 put each block on its own regressor, so no two placeholder
  constants of one regressor can merge; whether two of their forms share a family was not checked.
  (8) The novelty check of the random laws (`earlier_random_laws`) reads the random laws of Phase 18 and of the
  Phase 25 trials only; the first random law of d = 1, `exp(0.3448*x0*(2.8 - x0))`, has the form of the random
  law r03 of Phase 12, `exp(-0.357*x*(x - 2.4))`. (9) The "tensor" sieve of `baselines/multi.py` is the additive
  B-spline sieve with polynomial products of the standardized regressors added, not a full tensor product (its
  docstring says so). (10) The laws of group C are generated by `phase25_common.out_laws`: one sine or one arctangent
  per regressor, with parameter ranges from the families of Phase 18; only the bump of d = 1 has the form of a family
  of the fifth evaluation, and the product of two steps is new.
- **Engel curves with two regressors (Phase 28): what a reader should know.** (1) The figure `fig:enigh2-food`
  (`phase28_figure.py`, `phase28/figure.json`) was not fixed in advance: it was drawn after the records were read,
  as its caption and README §12.25 say. (2) The reduced-form check is
  recorded and does not enter the verdict, as for every d > 1 in Phase 26; here it could not, since the residual of
  log household size on the instruments is zero up to rounding and its spline would be built on that noise. (3) The
  constants are bounded by |c| ≤ 10: 12 of the 38 forms not rejected for food at home and 17 of the 37 for food away
  from home have a constant at the bound at their S minimizer (`phase28/summary.md` §1, "Details"), so the ranges
  over the forms not rejected are ranges over constants within the bound. (4) The docstring of
  `symiv.baselines.multi_exog` gives the spline in the residual 5 columns; the records have `cf_info.v_columns` = 4,
  as for `baselines/multi.py` (the bullet above). (5) `phase28/logs/report.log` (not in the repository) says "546
  lines" for a summary of 586 lines: the script counts the strings it joins, some of which end in a line break; the
  log and the file have the same modification time, so the committed file is the one that the logged invocation
  wrote. (6) The first smoke test,
  `phase28/smoke/`, was made by an earlier version of the script, with per-capita expenditure in hundreds of pesos
  and run records without `theta`; the committed script makes `phase28/smoke2/` (its docstring gives the command).
  Neither is read by the analysis. (7) The run had one worker and shared the machine with the four workers of
  Phase 26, so its wall times are upper bounds (§3.3).
- **The candidate records and the tests of the distance rule (Phases 29, 30 and 31): what a reader should know.** (1) The
  rule of Phase 30 and its three constants were chosen on the samples of Phases 26 and 27 after their results had
  been read; Phase 29 and `phase30/exploratory.md` are that exploration and are not evidence. (2)
  `phase29/candidates.jsonl` is not in the repository (104 MB); its gzip copy is. `phase29_rules.py` reads either,
  but `phase30.py --part exploratory` and `phase31.py --part exploratory` read the plain file only; when it is
  missing the reader returns no line, so each would write a report without samples over its committed
  `exploratory.md` (read from the code for Phase 31; not run): unpack the copy first (`gzip -dk experiments/phase29/candidates.jsonl.gz`). (3) The two scripts of the
  exploration count ties differently: `phase29_rules.py` treats a difference in error below 1e-6 as a tie, the code
  of Phase 30 a difference below 1e-9, and the same formula often enters a sample as two candidates (from a list and
  from a search) whose errors differ in the last digits; on the 972 samples of the exploration the new selection is
  closer than the original in 280 samples by the first count and in 314 by the second, and farther in 34 by both.
  The expectations of Phase 30 use 1e-9, as its specification says. (4) `phase30.py` replaces functions of the
  module `phase26` at start-up, as `phase27.py` does, and passes the phase number 26 to `records_task` of Phase 29
  so that the sample is drawn by the replaced function; the candidate record then carries `phase` 30. (5) The arm O
  is not run, so the records of Phases 30, 31 and 34 have no searches on y. (6) The design of Phase 30 has no
  heteroskedastic cell, no n = 250 or 4,000 and no first-stage coefficient below 0.4; that of Phase 31 has the
  heteroskedastic cell only, at n = 1,000 and the default first-stage coefficient. The statements of README §12.27
  and of the record's Section 7.3 about the used heteroskedastic samples of Phase 26 are computed from the candidate
  records of Phase 29 with `symiv.selection2` and printed in `phase31/exploratory.md`, except the medians of group
  B pooled over d = 2 and 3 in README §12.27; the statement of README §12.26 about the weakest instruments is
  computed in the same way and no committed script prints it (§6). (7) The tables of the record's Section 7 are set
  by hand from `phase30/expectations.md` and `phase30/summary.md` (Tables 7 and 8), from
  `phase31/expectations.md` (Table 9) and from `phase34/expectations.md` (Table 10). (8)
  `src/symiv/selection2.py` has no test file; its selection of the original rule is checked in every candidate
  record against the selection of the run record (`selected_ok`). (9) The trials of Phases 30 and 31 (`phase30/trial/`,
  `phase31/trial/`) are committed without their search fronts. (10) H3 of Phase 31 states a failure of the rule, so
  "MET" in `phase31/expectations.md` would mean that the distance selection lost against the original one; it is
  "NOT MET" by one sample (33 closer, 32 farther), which is not evidence that the distance selection is better or
  that the two are level: on the 144 samples of the same cell and groups in Phase 34 it is closer in 23 and farther
  in 42, as on the used samples of Phase 26 (34 and 63), so the count of Phase 31 did not repeat.
  (11) `phase31.py` replaces functions of the modules `phase26` and `phase30` at start-up and runs the loop of
  `phase30.py`; its candidate records carry `phase` 31. (12) The median errors of group B pooled over d = 2 and 3
  on the used heteroskedastic samples (0.162 against 0.121, README §12.27) were recomputed from
  `phase29/candidates.jsonl.gz` with `symiv.selection2` and found as stated; no committed file prints them.
- **The distance rule on the application (Phase 32) is post hoc.** Nothing in it was specified before the data
  were analysed; it was written after the results of Phase 28 had been read, and the constants of the rule were
  chosen on simulated samples of at most 2,000 independent observations, where the application has 32,007
  households in clusters. It is not a test of the rule. It has no job files, no log and no trial; its time is the
  sum of the `secs` of its records. It was not run a second time. The record's Section 7.5 has no table, and its
  numbers are copied by hand from `phase32/summary.md`. The compute table of the record supplement (Table S100) has no row
  for it.
- **The exploration of Phase 33 is not evidence, and the rule of Phase 34 came from it.** (1) Phase 33 was not
  specified in advance; its samples are the 3,384 of Phases 26, 27, 30 and 31, all read before; the thresholds of
  its three requirements were set after a first look at its tables; and the split by the parity of the seed index
  guards the constants of a rule, not the choice of which rules to try. It has no job files, no log and no trial,
  and two of its four parts were not timed. (2) One rule that chooses among the existing estimates meets the
  requirements on the held-out half (`flag+J` in `phase33/exploratory.md`: the formula of P where a test of the
  control-function condition rejects and J passes at 50%), at one setting of 36 and not on the half that chose its
  constants; no other does. (3) The rule tested in Phase 34 is not the setting that the even half chose (the test
  with the linear products at the level 0.001, and x2): its level 0.0001 and the squared products of its test were
  fixed by hand afterwards. (4) The extended
  regression has the form by which the heteroskedastic cell of the simulator breaks the control-function condition,
  and was built for that cell after its results had been read; the forms `even` and `sign` of Phase 34 are of the
  same kind, were written by the author of the rule and were tried on the exploratory draws of Phase 33 before the
  expectations were set. No failure of another kind is tested. (5) The thresholds of the thirteen expectations
  were set with exploratory draws of the same forms and sizes, and the used full samples, in view
  (`phase34/exploratory.md`). (6) The level 0.0001 of LM2 is a threshold of the rule, not a size: its chi-square
  reference takes no account of the estimated first stage or of the cross-validated basis, and it rejects in 21 of
  648 homoskedastic samples of Part N (6 of 72 at n = 2,000 with d = 3). (7) F6 of Phase 34 states a shortfall, so
  "MET" in `phase34/expectations.md` means that the reported estimate was farther from the law than the formula P
  selects at least as often as closer; N4 follows from N1, N5 and F7 are weak, and F5 is about Q4, which is
  recorded and not the rule under test. (8) `het = 0.1` is not in the design; the count on exploratory draws (LM2
  rejecting in 14 of 108 and the estimate farther in 12) is computed from `phase33/nonpar.jsonl` and no committed
  table prints it (§6.1). (9) `src/symiv/extcf.py` had no test file when Phase 34 was specified and run; its tests,
  `tests/test_extcf.py` (12 tests), were written afterwards and committed with Phase 35 (`b7fcccd`), so they did
  not guard the code during the test. In every record of Phase 34 the first step that
  it refits is checked against the recorded one (`first_step_reproduced` in Part N, `cf_ok` in Part F: 3,240 of
  3,240 and 648 of 648). (10) `phase34.py` replaces functions of the modules `phase26` and `phase30` at start-up,
  as `phase31.py` does. (11) The trial of Phase 34 (`phase34/trial/`) is committed without its search fronts.
  (12) The rule as tested is not defined when a regressor is exogenous and is its own instrument (the next item),
  and it was applied to no application as tested; inference after the pre-test is not addressed. (13) The test LM2
  takes the first-stage residual as known. On a toy design with one exogenous regressor in which the
  control-function condition holds exactly it rejects in most samples when the structural noise is small beside the
  estimation error of that residual (`phase35/null.md` §6; the next item). No sample of Phase 34 is in that
  regime, and no design with every regressor endogenous was run at small noise.
- **The extended first step on the application (Phase 35) is post hoc, and in an adapted form.** (1) Nothing in it
  was specified before the data were analysed: the script was written after the results of Phases 28 and 32 had
  been read, and the constants of the rule were chosen on simulated samples of 500 to 2,000 independent
  observations with every regressor endogenous, where the application has 32,007 households in clusters and an
  exogenous regressor. It is not a test of the rule. (2) The form applied is not the one that Phase 34 tested:
  `fit_extended_exog` is in the script, not in `src/symiv/extcf.py`, has 4 products where the rule has 2 d q, and
  was tested by no simulation with new samples; `tests/test_extcf.py` checks that it equals `fit_extended` when
  every regressor is endogenous, and no more. (3) What was fixed before what is known from the docstring of the
  script and from the two commits, not from a log: `b7fcccd` (13:50:09 on 2026-12-19) has the script, the check,
  the calibration and the toy design and no statistic of the adapted test on a survey outcome, and `60f9909`
  (13:54:37) the records of the application. By the docstring, the adaptation was fixed before any such statistic
  was computed, the code was tried on the data once before that, with its output unread and deleted, and the
  reading rule was fixed before the calibration was run. The repository cannot show the last two: the reading rule
  and the calibration are in the same commit. (4) The committed `null.jsonl` and `toy.jsonl` are each one pass of
  the code as committed: the lines of `null.jsonl` come in blocks of the three schemes for each share and sample,
  and scheme C, which the docstring says was added after the diagnosis of the toy design, is among them, so the
  records of an earlier pass of the calibration, if there was one, were not kept. (5) It has no job files, no log
  and no trial. The times are sums of the `secs` of the records (3,010 seconds for the 1,200 draws, which is about
  25 minutes with two workers if both were busy throughout; 52.0 seconds for the 24 runs); no wall time was
  measured, and the parts `check`, `toy`, `report` and `nullreport` were not timed. It was not run a second time.
  (6) The calibration bounds little: with 0 rejections in 200 draws the rate at 1e-4 is below 1.5% at the 95%
  level, not at 1e-4; at a nominal 5% the test rejects in 9.0% (standard error 2.0) under the main scheme, so its
  chi-square reference is not exact on this design; the outcomes are generated from the first-step fit of each
  run, so a share function outside the span of the basis, which could also make the test reject, is not covered;
  and the reading rule uses the whole sample, where the three rejections on the halves are read by the same rule
  with 1 rejection in 200 draws. (7) The toy design has one exogenous regressor, on which the rule as tested forms
  four of its eight products with rounding noise; the counts for that rule (40, 33, 9 and 0 of 40 at n = 3,000)
  are recorded beside those of the adapted test (40, 28, 12 and 0), and the diagnosis with the true shock was
  computed for the adapted statistic only. That the finding applies to the rule of Phase 34 rests on the two
  statistics being the same construction, not on a run of that rule on a design of its own kind. (8) The record's
  paragraphs on this phase have no table, and their numbers are copied by hand from `phase35/summary.md` and
  `phase35/null.md` (§6.1). The compute table of the record supplement (Table S100) has no row for it. (9) The script that recomputes the tables of `summary.md` from the records without the code of the phase, mentioned in the message of commit `60f9909` (952 cells, no mismatch), is `experiments/phase35_verify.py` (`python experiments/phase35_verify.py experiments/phase35`); it was added to the repository after that commit.
- **Phase 36 is exploratory, and some of its text does not follow from a rerun.** (1) Nothing in it was specified in
  advance. Its rules and intervals were tried on samples whose results had been read, the families of rules were
  written with those results known, and the levels 0.7 and 0.9 of the gate on the J test, the columns on derivatives
  and elasticities and the restriction of two families to one fallback were added after the first tables were read
  (`exploratory.md`, Q3). The split by the parity of the seed index guards the constants of a family and not the
  choice among families, and both halves have the same laws. (2) Its records are in subfolders, so they have no
  checksum and `clear_results.py` neither lists nor removes them (§5.4, §7). (3) `cache.pkl` is not rebuilt when
  the records it was made from change; delete it. (4) `phase36_inference.py` reads only the plain file
  `phase29/candidates.jsonl`, and its `--part verify` makes 300 draws per configuration by default where the
  committed file has 200. (5) Section 0 of `results.md`, section 4 of `strength.md` and the expected counts quoted in
  `exploratory.md` are fixed text. (6) The record gives 0.94 to 1.03 as the ratio of the standard error to the spread
  of the estimates and `results.md` gives 0.95 to 1.08: the first is computed with the median of the standard errors
  and covers the elasticity at the median point with P's basis, the second with their mean over both functionals and
  both instrument sets. (7) The shares that the record gives for a gate on the J test alone outside the class
  are those of the rule that reports the listed form where it passes and the spline elsewhere: 92, 85 and 73% at the
  levels 0.01, 0.05 and 0.1 and 17% at 0.7 (`rules.jsonl`, family `L-J(a)`, fallback `cf`, odd half, `far`); with the
  searches behind the same gate after the listed forms (family `LF-J(a)`) they are 98, 90, 85 and 23%. (8) The message
  of commit `cce9fd4` gives 23 to 37%, which are the shares of the second family at the levels 0.7 and 0.5, and says that all the formulas that the list-first
  rule adds outside the class are farther from the law than the spline; they are 25 of 26, as the record says. (9) The
  header of `exploratory.md` says that the checks of the candidate
  records hold in 2,688 of the 4,032 samples: those are groups A and B. Outside the class the check of the oracle's
  error does not exist and is recorded as null, which the count takes for a failure; no check is false. (10) No second
  run of a part is recorded, and the record's numbers are copied by hand except in Tables 2 and S101.
- **Phase 37: what a reader should know.** (1) One sample of the 972 has no records: $d$ = 1, law a4, design `hfs`,
  seed index 2. One of its 1,000 observations has $x$ = 49,065, where exp(0.14 x) in the law overflows in double
  precision; its outcome is infinite and the first step of the run (the pilot weight of the GMM selection) fails with
  `numpy.linalg.LinAlgError` before any estimator is computed. The job tried it twice in each of its 12 passes after
  the interruption, which left 24 error lines in `runs.jsonl`, and then stopped; the analysis and the tables score the
  971 others and say so. Only E10 uses that design: `expectations.md` has 3 of 161, and counted as a failure of F the
  sample would leave E10 at 4 of 162 (2.5%) against its limit of 10%. (2) `phase37_tables.py`, fixed with the
  specification, refuses an incomplete run, so the tables of the paper are written by `phase37_tables_971.py`, written
  after the run, which calls its functions unchanged on the 971 samples and adds a sentence on the missing sample to
  each caption. `phase37_figures.py`, `phase37_posthoc.py` and `phase37_snr.py` were also written after the results had
  been read, and the development on the samples (`phase37_cfdev.py`, `phase37_splinej.py`, `phase37_cfdev_tables.py`)
  after them: among the rules it compares on these samples it chose the one that a later evaluation tests, so its
  numbers are not evidence for that rule. (3)
  The intervals over laws of `summary.md` and of `posthoc.md` use the same seed (20261220) and 2,000 draws, but the
  first draws only the laws of the group and the second all 54 laws, keeping the samples of the group; for the ratio
  of E1 they are 0.364 to 0.798 and 0.352 to 0.814. (4) The run was interrupted once, between 07:34 and 07:37 on 20
  December, and continued from its records (§3.3); the time of `--part analysis` (about 40 s) is read from the times
  of its files, not from a log. (5) `clear_results.py` lists `laws.json` and `laws_d1.json` to `laws_d3.json`, which
  are data of the step and not results: restore them after a clear (§5.4, step 1). It does not list `search_cache/`,
  `pilot/`, `trial/` or `cfdev/`. (6) The numbers in the text of the paper are set by hand (§6.1): after a rerun the paper keeps
  the committed numbers until its sources are edited, while its tables and figures follow the records once their
  scripts are run (§5.4, step 31).
- **Phase 38: what a reader should know.** (1) One sample of the 792 lacks one record: d = 2, law a4, design `hfs5`,
  seed index 0. It has its run, analysis, candidate and formula records; its further computations stop with a
  `ValueError` in the step that evaluates the elasticities of the spline for its intervals, because the set of
  interior points of the sample over which the elasticities are averaged is empty. The job tried it twice in each of
  its 12 passes, which left 24 error lines in `extras.jsonl`, ran the analysis and ended as failed
  (`phase38/logs/chain_failed.txt`). The analysis and the tables are of the 791 others and say so; F reports no
  formula for that sample, which belongs to the cells of E6, E7 and E9. Counted as a sample in which the check does
  not reject, E6 would be 99 of 108 against at least 70%, and the part of E9 for `hfs5` 1 of 108; that E7 does not
  change whatever F3 is taken to report there is stated in Section 6.4 of the paper and is not computed by a
  committed script. (2) A rerun of the step therefore ends with an error code and both drivers go on (§5.4, step
  32). (3) The description of the job was renamed `jobs/phase38.job.json.ended` after it ended, so that
  `jobs/resume_all.ps1` does not start it again; to run the job again, rename it back. (4) The laptop was in
  hibernation or standby three times during the run, about 12.3 hours in all; the run went on from where it was,
  the wall time and eight records carry that time, and the dates of the three periods come from the system event
  log of the machine, which is not in the repository (§3.3). (5) `phase38_tables.py` was written after the results
  had been read, and so were the intervals over laws of Table S26; unlike `phase37_tables.py` it was not fixed
  with the specification. (6) `clear_results.py` lists `laws.json` and `laws_d1.json` to `laws_d3.json`, which are
  data of the step and not results: restore them after a clear (§5.4, step 1). It does not list `search_cache/`,
  `logs/` or `trial/`. (7) The numbers in the text of the paper are set by hand (§6.1): after a rerun the paper
  keeps the committed numbers until its sources are edited, while its tables follow the records once
  `phase38_tables.py` is run (§5.4, step 32). (8) The analysis and the tables were not timed.
- **The generation study of Phase 25 stopped on its time budget.** `phase25_generation.py` ended its run with 27 of
  its units not run; the marker `phase25/trial/gen_done.txt` was written by hand so that the job is not restarted at
  logon, and the report was regenerated from the 63 samples that were run.
- **Trial folders.** `phase18/trial/`, `phase19/trial/`, `phase21/trial/`, `phase24/trial/`, `phase25/trial/`,
  `phase26/trial/`, `phase27/trial/`, `phase30/trial/`, `phase31/trial/`, `phase34/trial/` and `phase37/trial/` (without its
  `search_cache/`) are committed, unlike those of Phases 14 to 17, which `.gitignore` excludes. They hold runs on trial seeds (or on the trial runs of Phase 17, which are
  not in the repository, so `--trial` of the Phase 19 scripts cannot be repeated from a clone). None is a result.
- **The tables of Phases 18 to 22, 24, 30, 31 and 34 in the record are set by hand.** No script writes them (§5.8, §6.1), so after a
  rerun the record keeps the committed numbers until its sources are edited. The tables of Phase 28 are written from
  its records by `phase28_tables.py` and those of Phases 26 and 27 by `phase26_tables.py`; run them after a rerun
  and before the build (§5.8).
- **Printed numbers in older files.** The summaries and docstrings written before the build of 50 and 147 pages
  name sections and tables of the record by their earlier numbers; §6.1 has the conversion.
- **Workers and wall times that were not recorded.** The logs of Phases 19 and 21 do not give the number of
  workers; the records of Phase 20 give seconds per unit and no wall time; the draw of the laws of Phase 18 was not
  logged; the reports of Phases 18 to 22, the table by seed, the figure of Phase 20, the steps of
  `defect_b_ar_pinv.py`, the checks of the draws of Phases 24 and 27, the tables and the figure of Phase 28, the first 12 candidate
  records of Phase 29, `phase29_rules.py`, the parts `count` and `exploratory` of `phase30.py`, of
  `phase31.py` and of `phase34.py`, the parts `nonpar` and `rules` of `phase33_explore.py`, the parts `check`, `toy`, `report` and `nullreport` of `phase35_enigh2_extcf.py`, `phase36_strength.py`, the three table scripts of Phase 36, the part `load` of `phase36_listfirst.py` and the parts `flags` and `report` of `phase36_inference.py`, the parts `count` and `analysis` of `phase37.py` (the
  second has the times of its files), `phase37_tables.py --laws`, `phase37_tables_971.py`, `phase37_figures.py`,
  `phase37_posthoc.py`, the part `report` of `phase37_cfdev.py`, the parts `count` and `analysis` of `phase38.py` and `phase38_tables.py` were not timed; the two times of Phase 35 are sums over records and not wall times; whether the machine ran other jobs during the runs of Phases 30, 31 and 34 was not
  recorded (§3.3).
- **Timestamps** in the logs and in this guide are local time (UTC+1).

---

## 9. Licence, citation and contact

The code, scripts and run records are the work of Manuel Sanchez and are released under the MIT licence
(`LICENSE`); the LaTeX sources, the PDFs and the figures in `paper/` (the paper, its supplement, the record and the
record supplement) are under CC BY 4.0 (`paper/LICENSE.md`); the third-party data are not
redistributed and remain under their sources' terms (§2). Cite the paper and this repository's commit hash
(`git rev-parse HEAD`), or the Zenodo DOI of the release, when reporting a replication; `CITATION.cff` has the
citation. For double-blind review, remove this section from the submitted copy.

## 10. Machine-checked proofs (Lean 4)

The deterministic content of the theory of the record (THEORY.md; Appendix A of the record and Section S4 of the record supplement) is formalized in Lean 4 with Mathlib under `lean/`: one file per result, except Lemma 2, Corollary 1.1 and Lemma 4(b), whose proofs apply cited theorems, and Proposition 1.2, Lemma 5, Proposition NS and Proposition ND, which were added after the formalization and are not machine-checked; the deterministic steps of Proposition 1.3 are in the file `PilotWeight.lean` (the names are those of THEORY.md and of the labels in the record's source, see §6.2). The four results of the paper (Lemma 1, Proposition 1, Theorem 1 and Corollary 1, on the procedure built on the control function; §6.2) are not formalized. The files are in `lean/SymbolicIV/`, the specification of what each file proves in `lean/FORMALIZATION_PLAN.md`, and the outcome in `lean/REPORT.md`. The probabilistic tools that Mathlib does not provide (the matrix Bernstein inequality, the Hsu–Kakade–Zhang quadratic-form inequality, McDiarmid's inequality, the central limit theorem and Slutsky's lemma) enter as named hypotheses; everything from those tools onward is checked by the kernel.

To re-check: install elan (https://github.com/leanprover/elan), then from `lean/` run `lake exe cache get` (downloads the prebuilt Mathlib, about 7 GB, into the git-ignored `lean/.lake/`) and `lake build`. The toolchain is pinned by `lean/lean-toolchain` (Lean 4.35.0) and `lean/lake-manifest.json` (Mathlib v4.35.0). A successful build ends with `Build completed successfully`; every `#print axioms` line in the output must list only `propext`, `Classical.choice` and `Quot.sound`. On the author's laptop the full build takes about two minutes after the cache download.
