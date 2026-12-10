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
instrument of intermediate strength (README §12.15), on 2026-12-08; and Phase 17, a fifth evaluation specified before its data were drawn, of the amended report on thirty-two new laws against four other estimates, with a study of the size of the report's test, a study of the sensitivity to three tuning constants and the functionals of an Engel curve on ENIGH 2022 (README §12.16), on 2026-12-08 and 2026-12-09. Every result file is committed under `experiments/phase*/`, and none was edited by hand: the
summaries are written by the report scripts from the run records, and README §12 quotes those summaries.

The working paper is two documents, `paper/main.tex` (the paper) and `paper/supplement.tex` (the supplement, whose
sections, tables, figures, equations and results are numbered with an S). §5.8 says how to build them, §6.1 maps
every table and figure of both to the script and file that produce it, and §6.2 gives the correspondence between
the numbers of the results there and the names used in THEORY.md and the Lean files.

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
identified` and `rejected`; the paper and the summaries (`*.md`) of Phases 12 to 17 call them concordant, discordant
and rejected, and the run records keep the names of the code (§7).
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

The replication is the full rerun; a shorter recomputation checks it:

- **The full rerun** (§5.4; about 62 hours of compute for Phases 2 to 10 and, as measured on a shared machine, up to about 95 more for Phase 11, about 28 more for Phase 12, about 11 more for Phase 13, about 7 more for Phase 14, about 3.6 more for Phase 15, about 4.3 more for Phase 16 and about 34 more for Phase 17). It runs every search and every analysis from an empty
  results directory. The searches themselves are stochastic (§3.4), so the rerun reproduces the recovery rates in
  distribution, within the intervals printed in each summary, and the data-only statistics exactly (§5.7).
- **The check: recompute from the saved searches** (§5.5; about 13 hours, about 8 more for the Phase 11 re-analyses, about 24 more for Phase 12, summed over its runs, about 8 more for Phase 13 and up to about 6 (the scoring was not timed apart from the searches) more for the scoring and the analysis of Phase 14, up to about 3.6 more for Phase 15, of which the scoring, not timed apart from the searches either, is all but two minutes, and up to about 4.3 more for Phase 16, of which the scoring of its 384 saved fronts, not timed apart from the searches either, is all but the 47 seconds of the analysis, and up to about 34 more for Phase 17, of which 15.0 are the run step, whose scoring of the 1,420 saved fronts was not timed apart from the searches either, 8.4 the analysis, 8.4 the size study, 1.5 the sensitivity study and half an hour the analysis of the ENIGH functionals). Every symbolic-regression search from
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
| `src/symiv/` | The method: data-generating processes, instrument bases and the GMM criterion, the PySR wrappers and the Julia loss, GMM refits with the pilot robust weight or the candidate's own two-step weight, selection rules, recovery and error metrics, the identification diagnostic, the reduced-form check of the selected formula (`reduced_form.py`), the template library, the baselines. |
| `experiments/*.py` | One script per experiment stage (§4). Each writes one JSON line per run and a Markdown summary. |
| `experiments/phase2/` … `phase17/` | The run records (`*.jsonl`, `*.json`), the summaries (`*.md`) and the figures (`*.png`) that README §12 quotes (§7 lists them with record counts). |
| `tests/` | 104 pytest tests: 101 pure-Python tests run by default (two of them, in `test_reduced_form.py`, are of the reduced-form check), 2 PySR integration tests (marker `julia`) and 1 DeepIV training test (marker `slow`). |
| `README.md`, `THEORY.md` | The research plan with results (§12) and the theory with proofs and a referee log. |
| `replication/requirements-frozen.txt` | The exact Python environment of the reported runs (`pip freeze`). |
| `replication/julia/Project.toml`, `Manifest.toml` | The exact Julia environment that PySR installed (SymbolicRegression.jl 2.5.1 and its dependency tree). |
| `replication/checksums.sha256` | SHA-256 of every committed result file (153), to check a download is intact. |
| `replication/clear_results.py` | Removes or moves aside the committed results so a rerun starts from scratch (§5.4). It leaves `experiments/phase12/DECISION.md` in place: that file is the rule written before the results of Phase 12, and no script regenerates it. |
| `replication/run_all.cmd`, `run_all.sh` | The chain of §5.4 for Phases 2 to 17 in order, Windows and POSIX. |
| `experiments/resume_jobs.cmd` | Resumes the last compute chain after an interruption (Windows). |
| `paper/` | The working paper: `main.tex` and `supplement.tex`, which share `preamble.tex`, `sections/*.tex` and `references.bib`; `build.cmd` and `build.sh` build `main.pdf` and `supplement.pdf` (§5.8). |
| `data/` | Not in git. The four public application files, downloaded by `experiments/fetch_data.py` (§2). |

---

## 2. Data availability and provenance

**Simulated data (README §12.1 to §12.4, §12.6 to §12.8, the simulated environments of §12.5, the confirmatory
evaluation of §12.11, the second evaluation of §12.13, the third of §12.14, the fourth of §12.15 and the fifth of §12.16).** All samples are generated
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

**Four public third-party files (README §12.5, §12.9, §12.10, §12.11, §12.14, §12.16, §8.3).** All are downloaded by `python experiments/fetch_data.py`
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
| `data/bayesm_3.1-7.tar.gz` | CRAN source tarball of the R package **bayesm** 3.1-7 (licence GPL ≥ 2), `https://cran.r-project.org/src/contrib/bayesm_3.1-7.tar.gz`, or `.../src/contrib/Archive/bayesm/bayesm_3.1-7.tar.gz` once a newer bayesm is on CRAN | contains `bayesm/data/orangeJuice.rda` | 2,221,868 bytes; `d207debbb7c6a4e37ed2b45336df156e454f3a214d90d24e1bca8a2ba8704999` |
| `data/orangejuice_yx.csv`, `data/orangejuice_storedemo.csv` | the two data frames of `orangeJuice.rda`, read with the Python package `rdata` (pyreadr does not read this file) and written as CSV by `fetch_data.py` | 106,139 store-product-weeks (`store`, `brand`, `week`, `logmove`, `constant`, `price1` … `price11`, `deal`, `feat`, `profit`); 83 stores with demographics | 17,398,954 bytes; `acbbae9b683ee1fba5d3baa43181ad3ba10376e57130ed750c4bcf0a23372774` and 16,256 bytes; `c2acbeb0b5ef56835ff22e74b06a43fddaa2c8d52e86ed0e58ebcb464b4c3682` |

If a URL has moved, obtain the same file from the source named above, place it in `data/` under the same name, and
compare its SHA-256 with the table (`sha256sum data/ak91.dta`, or `Get-FileHash data\ak91.dta` in PowerShell).
`fetch_data.py --np-version X` fetches another np version; the CSV checksum above applies to the Engel95 frame as
shipped in np 0.70-5, so after a version change compare the row count (1,655) and the columns instead;
`--bayesm-version X` does the same for bayesm. The Phase 10 scripts build their samples from these CSV files: the
ENIGH sample is selected in `phase10_enigh.load` (32,007 households), and the wholesale cost of the orange-juice
application is computed in `phase10_oj.load` as price × (1 − `profit`/100).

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
Disk: the committed results are 135 MB, the data files and the archives they come from 55 MB; the virtual environment is 2.1 GB, of which Julia,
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
| Phases 9 and 11 again with the corrected recovery check: `phase9.py --part analyze`, `phase11_arms.py --part compute` | the 180 runs of the two held-out laws whose count of constants changed, in each | about 4 h of wall time for the two steps together, from the log timestamps | 2 workers each, one after the other, while the Phase 12 searches ran |
| Every report script, `phase12_tables.py` | | seconds | |
| `pytest` / `pytest -m julia` / `smoke_pysr.py` | 101 / 2 / 1 | 20 s / about 1 min / about 6 min (two searches of about 2.5 min each plus Julia's start-up) | |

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
time would need; in wall time the whole of Phase 12 took about eight hours. Table S37 of the supplement (compute)
and the figure of about 185 hours in the paper's replication statement include it.

Phase 13 adds about 11 hours: seconds for the count and for the recount at other weights, about three minutes for
the three bands, 0.85 hours for the reports with the untrimmed distance, minutes for the fits of the selected form
and for the score of the search's own pick, 1.8 hours for the reports of the pool, 1.0 hour for the band from the
formula confidence set, 3.2 hours for the repeated searches, 1.6 hours for the verdict over the whole accepted set,
minutes for the conditions of the theory and for the guards one at a time, 1.0 hour for the report without the
guards and about 1.2 hours for the four searches pooled. The steps without a search sum to about 8
hours. These figures are the durations of the jobs as launched, with the numbers of workers shown, and not sums
over run records (except where the table says so); the reports of the pool, the formula band, the whole accepted
set, the unguarded report and the pooled searches shared the machine with other jobs, so their times are upper
bounds. Table S37 and the figure of about 185 hours do not include Phase 13.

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
scoring of the saved fronts without the searches was not timed apart (§5.5). Table S37 of the supplement and the
figure of about 185 hours do not include Phases 13 to 17; the paragraph after that table in the supplement gives
their times.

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

### 4.2 The scripts `experiments/`

Conventions shared by every script: one JSON line per run, keyed by the run's design, law, n, seed and setting;
a script **skips runs already in its output file**, so an interrupted job resumes and a finished one does nothing
(§5.4 says how to start from scratch); `--shard i --of m` splits a grid over processes; `--limit N` stops after N
runs (for timing); `--workers` sets the analysis processes. Logs of long jobs go to `experiments/phase4/logs/` and
`experiments/phase8/logs/` (git-ignored); those of Phase 11 went to `logs/` at the repository root and to
`experiments/phase11/logs/`, and those of Phase 12 to `logs/phase12-*.log`, those of Phase 13 to `logs/phase13_*` those of Phase 14 to `logs/phase14_*`, those of Phase 15 to `logs/phase15_*`, those of Phase 16 to `logs/phase16_*` and those of Phase 17 to `logs/phase17_*` and `logs/p17enigh_*` (git-ignored). `phase2.py` and `phase3.py` select with `OLD_RULE` (the two-step statistic,
BIC, no structure term); every other script uses the defaults of `symiv.selection`.

| Script | Does | Reads | Writes | Flags |
|---|---|---|---|---|
| `fetch_data.py` | downloads the four data files (§2) | the URLs | `data/ak91.dta`, `data/engel95.csv`, `data/enigh2022.csv`, `data/orangejuice_yx.csv`, `data/orangejuice_storedemo.csv` | `--only ak`, `engel`, `enigh` or `oj`; `--np-version`, `--bayesm-version` |
| `phase10_enigh.py` | Engel curves on ENIGH 2022, 8 shares × 3 subsamples, weights and tests clustered by primary sampling unit; `--holdout` runs the method on half of the sampling units and tests the selected formula on the other half | `data/enigh2022.csv`, `phase10/enigh.json` (with `--reanalyze`) | `phase10/enigh.json`, `enigh.md`; `enigh_holdout.json`, `enigh_holdout.md` | `--shares`, `--subsamples`, `--reanalyze`, `--holdout` |
| `phase10_oj.py` | The shape of demand for orange juice, 11 products × 2 sets of controls, clustered by week; `--part independence` repeats the S tests of the textbook and selected forms with the store-weeks treated as independent | `data/orangejuice_yx.csv`, `phase10/runs.jsonl` | `phase10/runs.jsonl`, `independence.jsonl`, `summary.md` | `--part run`, `independence` or `report`; `--brands`, `--specs` |
| `phase11_checks.py` | The ENIGH figure and four checks of the applications of Phase 10, no searches: `--part figure`, `critical` (χ²(K − p) critical values), `holdout` (the hold-out statistic with the estimation error of the constants), `bic` (ln of the number of clusters in the penalty; `--runs oj` does the orange-juice runs only), `bic_verdicts`, `bic_ar`, `optimizer` (the S statistic against the number of starts), `optimizer_set` (the confidence set; `--runs 64` and `--runs 16` redo the near-critical candidates with more starts), `report` | `data/enigh2022.csv`, `data/orangejuice_yx.csv`, `phase10/enigh.json`, `enigh_holdout.json`, `runs.jsonl` | `phase11/parts/<part>.json`; `phase11/checks.md`, `checks.json`; `paper/figures/enigh_food.pdf`, `enigh_food_subsamples.pdf` and PNG copies in `phase11/`. `--part figure` also draws the selection of the method when `phase12/apps_enigh.jsonl` exists, so the figure of the paper is drawn after `phase12_apps.py` | `--part` (one or more), `--runs` |
| `phase11_arms.py` | Five candidate sets under the final rule on the saved searches of Phase 9 (the method, templates only, plain + templates, all but templates, distilled + templates), with paired comparisons, the S test of the templates-only pick, the templates with a J test in place of the criterion (computed in `report` from the scored candidates), and Wilson intervals for the tables of the supplement's Section S9 (Section 5 of the paper when the script was written, which is the name its output uses): `--part compute`, `report` | `phase9/runs-*.jsonl`, `phase4/runs-breadth-*.jsonl` and `runs-headline-0.jsonl` (the saved searches), `phase9/analysis.jsonl` (the check against Phase 9) | `phase11/arms.jsonl`, `arms.md` | `--part --workers --limit` |
| `phase11_calibrated.py` | A simulation calibrated to the ENIGH food-at-home sample, three planted laws: `--part A` the clustered S tests of the three forms on 500 replications each; `--part B` the whole method (`phase6_engel.run_one`) on 20 replications each; `--report` | `data/enigh2022.csv`, `phase10/enigh.json` (the selected formula), `phase11/population.json` if present | `phase11/population.json` (the planted constants), `calibrated-A.jsonl`, `calibrated-B.jsonl`, `calibrated.md` | `--part A` or `B`, `--shard --of --limit`, `--report` |
| `phase11_rerun.py` | The units of `phase2.py --part main` (`--part p2`) and of `phase3.py` (`--part p3`) again, same seeds, with every Pareto front saved and every candidate list selected under `OLD_RULE` and under the defaults of `symiv.selection` | | `phase11/rerun-p2-{shard}.jsonl`, `rerun-p3-{shard}.jsonl` | `--part p2 p3`, `--shard --of --deep-threads --limit --out-dir` |
| `phase11_rerun_report.py` | | `phase11/rerun-*.jsonl`, `phase2/runs.jsonl`, `phase3/runs-*.jsonl` (for the comparison with the original runs) | `phase11/rerun.md` | `--dir --out` |
| `phase11_oj.py` | The 22 orange-juice runs of `phase10_oj.py` (controls `promo` and `cross`) again, with the fronts and every scored candidate saved; the selection with ln n and with ln(weeks), the report of each, and the S tests against χ²(K) and χ²(K − p): `--part run`, `report` | `data/orangejuice_yx.csv`; `phase10/runs.jsonl` (for the comparison with the first run, in `report`) | `phase11/oj.jsonl`, `oj.md` | `--part --brands --specs` |
| `phase12.py` | The confirmatory evaluation, specified in its docstring before any of its data were drawn: `--part laws` draws the twelve random laws; `search` runs a plain and a distilled search for each of the 748 runs and saves the fronts (`phase4.run`); `compute` refits and scores every candidate once per run and selects under six candidate sets (c, a, b, f, e, p), with the identification report of the primary set (the menu with a J test is computed in the report from the scored candidates); `report` calls `phase12_report.py` | `phase12/laws.json`; `phase12/runs.jsonl` (for `compute`); `phase12/arms.jsonl` (for `report`) | `phase12/laws.json`; `phase12/runs.jsonl`; `phase12/arms.jsonl`; `phase12/summary.md` | `--part laws`, `search`, `compute` or `report`; `--workers` (default 3), `--limit` |
| `phase12_report.py` | The tables of `phase12/summary.md`; written before any result was read; called by `phase12.py --part report` | `phase12/arms.jsonl`, `laws.json` | `phase12/summary.md` | |
| `phase12_inference.py` | For every one-regressor run, the formula the primary set selected on the run's sample is estimated by two-step GMM on that sample and on an independent one, with delta-method intervals for the function at the quartiles of X and the elasticity at the median, compared with the law; `--report` writes the summary | `phase12/arms.jsonl` | `phase12/inference.jsonl`; `phase12/inference.md` | `--workers` (default 3), `--report` |
| `phase12_oracle.py` | The same intervals when the form is the law's own: log and power laws in D1, D2, D3, 150 fresh samples each. Written after the results of the inference experiment were read | none (simulates) | `phase12/oracle.md` | none |
| `phase12_tables.py` | Formats the rows of five tables from the records, the paper's Tables 4, 5 and 6 (`tab:conf-error`, `tab:conf-verdict`, `tab:conf-recovery`) and the supplement's Tables S4 and S5 (`tab:conf-laws`, `tab:conf-inference`), and writes them between the markers `% BEGIN conf-X` and `% END conf-X` (X = `recovery`, `laws`, `error`, `verdict`, `inference`); also writes the counts quoted in the text. The script looks for each pair of markers in `paper/sections/confirmatory.tex` and in `paper/sections/supp-first.tex`, where the tables by law and of the intervals are since they moved to the supplement; with the committed records it leaves all five blocks unchanged | `phase12/arms.jsonl`, `inference.jsonl`, `laws.json` | `paper/sections/confirmatory.tex` and `supp-first.tex` (the marked blocks only), `phase12/facts.json` | none |
| `phase12_enigh.py` | The ENIGH food-at-home run across instrument sets (K = 8, 16, 24, 48) and three groups of household size: the saved candidates of the full-sample run scored again, no search | `data/enigh2022.csv`, `phase10/enigh.json` | `phase12/enigh_bases.json`, `enigh_bases.md` | none |
| `phase12_apps.py` | The applications selected again with the plain front and the templates, from the saved searches: `--part run` (parts `fes`, `oj`, `ak`, `holdout`, `enigh`, `calibrated`), `--part report`. No search; what cannot be determined without one (two hold-out shares, one Angrist–Krueger instrument set) is reported as not determined | the four data files; `phase6/engel.json`, `phase6/ak.json`, `phase10/enigh.json`, `enigh_holdout.json`, `phase11/checks.json` (the corrected hold-out statistics), `phase11/oj.jsonl`, `calibrated-B.jsonl` | `phase12/apps_{fes,oj,ak,holdout,enigh,calibrated}.jsonl`; `phase12/apps.md` | `--part run` or `report`; `--only`; `--workers` (default 5) |
| `phase12_ak.py` | The Angrist–Krueger stress test with the candidates of the method: one plain search on the 30,000-observation subsample (skipped if `ak_method_front.json` exists), pooled with the eleven templates; selection and report as in `phase6_ak.py` | `data/ak91.dta`; `phase12/ak_method_front.json` if present | `phase12/ak_method_front.json`, `ak_method.json`, `ak_method.md` | none |
| `phase13_decomp.py` | The three outcomes of the confirmatory evaluation kept apart, for the method (candidate set c) on the one-regressor runs: by group of runs, the runs in which a candidate has the true form and those in which it is selected; the runs whose selected function is within 0.2 sd of the law; the runs reported as concordant and how many of those are within 0.2; the concordant runs with and without the true form among the candidates. A count, no new computation. The supplement's Table S3 is this file | `phase12/arms.jsonl` | `phase13/decomp.md` (also printed) | none |
| `phase13_band.py` | A 95% uniform (sup-t) band for the sieve-2SLS curve of every one-regressor run of Phase 12, in the manner of Chen and Christensen (2018): the data drawn again from the run's seed, the curve of Phase 12 computed again (`symiv.baselines.fit_sieve_iv` with the run's criterion), a heteroskedasticity-robust sandwich variance of the sieve coefficients, pointwise standard errors on a grid of 100 points between the 5th and 95th percentiles of x, and the critical value from 2,000 Gaussian draws of the coefficients. J is treated as fixed, with no correction for its choice. `--variant cv` (the default) takes the cross-validated J of Phase 12 and the HC0 variance; `Jplus2` takes min(J_cv + 2, 10) and `J10` takes 10 in every run, both with the variance multiplied by n/(n − J). The two variants were added after the first results were read. The band is compared with the law and with the formulas selected by candidate sets c and a. `--check N` reproduces the stored error of the sieve curve for N runs; `--report` writes the summary | `phase12/arms.jsonl`; simulated samples | `phase13/band.jsonl` (`cv`), `band_Jplus2.jsonl`, `band_J10.jsonl`; `phase13/band.md` | `--variant cv`, `Jplus2` or `J10`; `--workers` (default 3); `--limit`; `--check N`; `--report` |
| `phase13_untrimmed.py` | The identification report of Phase 12 with the distance between formulas computed without trimming. `symiv.identification.identification_report` measures the distance of each formula of the confidence set from the selected one with the 5% largest squared differences dropped (`distance`, which the verdict uses) and over the whole sample (`distance_full`); Phase 12 saved the verdict only. The report of candidate set c is computed again for every one-regressor run by the call of `phase12.compute`, with the candidates read from `phase12/arms.jsonl` in their stored order and not scored again, and the verdict is formed a second time with `distance_full` (τ = 0.2). `--check N` compares the report of N runs with `diagnostic` of `arms.jsonl`; `--report` writes the summary | `phase12/arms.jsonl`; simulated samples | `phase13/untrimmed.jsonl`; `phase13/untrimmed.md` | `--workers` (default 2); `--limit`; `--check N`; `--report` |
| `phase13_selfcheck.py` | Three fits of the selected form. The identification report takes as its reference function the two-step GMM refit of the selected form and compares with it the S-minimizing fit of every candidate of another form that the S test does not reject. Two comparisons that the report does not make are made here for the selected formula of candidate set c in every one-regressor run: the S-minimizing fit of the selected form itself against the reference function, and the fit that the selection scored (pilot weight; the function whose error the tables report) against the reference function. The data are drawn again from the run's seed and the first lines of `identification_report` are repeated with its defaults (bound 10, envelope factor 3, cap factor 5, sd floor 0.1). Distances as in the report: root mean square over the sample, trimmed (the 5% largest squared differences dropped) and untrimmed, divided by the sd of the reference function floored at a tenth of that of y. The S statistic is stored next to that of Phase 12 (they are equal in every run); `--report` writes the summary | `phase12/arms.jsonl`; simulated samples | `phase13/selfcheck.jsonl`; `phase13/selfcheck.md` | `--workers` (default 2); `--limit`; `--report` |
| `phase13_poolreport.py` | The identification report for the pool. Phase 12 computed the report for candidate set c only. Here `identification_report` is called for candidate set a (the four sources) on every one-regressor run: the pool's selected formula as the reference, the pool's candidates read from `phase12/arms.jsonl` and not scored again, the data drawn again from the run's seed. Each row has the verdict with the trimmed distance (the report's) and with the untrimmed one, the size of the confidence set, the largest distances, the pool's recovery, error and coverage from `arms.jsonl`, the method's verdict and whether the two selections are the same formula. No search. `--report` writes the summary: the verdicts against the truth under both distances, by group of runs, and the cross-table with the method's verdicts | `phase12/arms.jsonl`; simulated samples | `phase13/poolreport.jsonl`; `phase13/poolreport.md` | `--workers` (default 2); `--limit`; `--report` |
| `phase13_plainsr.py` | The squared-error search with its own pick. Phase 12 saved, for every run, the formula that PySR picks from its squared-error front by its default rule (the one PySR calls "best"), with the constants PySR fitted by least squares (`fronts.plain.pick` in `phase12/runs.jsonl`). The script draws the data of each of the 748 runs again and scores that formula as Phase 12 scores a selection (`symiv.recovery.form_recovered`; `symiv.metrics.relative_error`, the RMS error over the sample in sd of the law), next to the method's recovery and error and the error of the sieve curve read from `phase12/arms.jsonl` (set c; set p, the plain front alone, for the 60 runs with two regressors). One process; it writes the records and the summary in one pass and overwrites both. No search | `phase12/runs.jsonl`, `phase12/arms.jsonl`; simulated samples | `phase13/plainsr.jsonl`; `phase13/plainsr.md` | none |
| `phase13_formulaband.py` | A band for the function from the formula confidence set. For every one-regressor run, the set of functions f_s(·; θ) with s a candidate of set c and θ such that the guarded AR statistic of the report (sample envelope, winsorized weight, as in `identification_report`) is at most the χ²(K) critical value at 0.95; its pointwise envelope on the grid of `phase13_band.py` (100 points between the 5th and 95th percentiles of x) is the band, and the script records whether it contains the law on the whole grid, the share of grid points covered, the half-widths and the largest miss in sd of the law, the number of forms in the set and whether the set is empty. The constants are explored by sampling and not solved exactly: 1,200 normal proposals around the S-minimizing constants at several scales of the Wald standard errors, then two rounds of proposals around the accepted points that are extreme on the grid, from a generator seeded by the run's identity (§3.4). The computed band is therefore an inner approximation: its coverage and its width can only understate those of the exact envelope. No search. `--report` writes the summary | `phase12/arms.jsonl`; simulated samples | `phase13/formulaband.jsonl`; `phase13/formulaband.md` | `--workers` (default 2); `--limit`; `--report` |
| `phase13_weight.py` | Recovery of the form under other weights of the structure term. The criterion is J + p ln n + w · nodes · ln(m) with w = 0.5; `phase12/arms.jsonl` stores for every candidate its score at w = 0.5, its numbers of nodes and constants and whether it has the form of the law, so the selection is made again at w = 0, 0.25, 0.5, 1 and 2 as score(0.5) + (w − 0.5) · nodes · ln(m), with ties broken by constants and then nodes as in Phase 12, for candidate sets c and a. No refit, no data. The summary states that at w = 0.5 the recount gives the stored selection in 688 of 688 runs for each set. Only the form can be recounted: the error of the selected function was stored for w = 0.5 only | `phase12/arms.jsonl` | `phase13/weight.md` | none |
| `phase13_reruns.py` | The search repeated on the same data. A subset of the one-regressor runs of Phase 12, fixed by rule before any result was read (the lowest seeds of each cell: 4 per cell in the grids `fresh` and `held`, 3 in the grid `random`; 152 runs), is searched three more times: `phase4.run` with the plain generator only, the call Phase 12 made without the distilled search, no `random_state`. Each front is scored as candidate set c by `phase12.compute` itself, called with an empty distilled front and an empty library path, with the same refit, criterion and identification report. Repetition 0 in the report is the search of Phase 12. `--check` verifies on three runs that, given the front of Phase 12, the scoring reproduces the record of set c and its report in `phase12/arms.jsonl` exactly; `--count` prints the number of runs in the subset; `--report` writes the summary | `phase12/runs.jsonl`, `phase12/arms.jsonl`; simulated samples | `phase13/reruns.jsonl` (the searches), `reruns_arms.jsonl` (the scoring); `phase13/reruns.md` | `--workers` (default 2); `--limit` (at most this many run-repetition pairs); `--check`; `--count`; `--report` |
| `phase13_fullset.py` | The verdict of the report over the whole accepted set. `identification_report` compares one fit per candidate form (its S-minimizing constants) with the reference fit of the selected form. For candidate set c in every one-regressor run the script computes the guarded AR statistic of the selected form at its reported (two-step) constants; the diameter of the accepted set, the largest distance of the report (trimmed, and untrimmed) from the reference function to f_s(·; θ) over every candidate s, the selected one included, and every θ with AR_s(θ) at most the critical value; a verdict from these (rejected if the selected form fails its S test; concordant if the reported constants are accepted, no accepted constant is at the bound and the diameter is at most τ = 0.2; discordant otherwise); and the event of the paper's guarantee for the report as computed (a candidate has the true form, the report is concordant, and the 10%-trimmed distance from the law to the reference function in the report's scale exceeds 1.027 τ). The accepted constants are explored by sampling as in `phase13_formulaband.py` (normal proposals around the S-minimizer at four scales of the Wald standard errors, then two rounds around the accepted points farthest from the reference function; generator seeded by the run's identity, §3.4), so the diameter is a lower bound. On the 152 runs of the subset of `phase13_reruns.py`, every accepted form with two constants also gets the diameter from a grid of 81 × 81 points over ±8 Wald standard errors (there is no flag for it). No search. `--report` writes the summary, with the verdict at other thresholds (0.05 to 1.0) and the concordant runs whose confidence set holds one form | `phase12/arms.jsonl`; simulated samples | `phase13/fullset.jsonl`; `phase13/fullset.md` | `--workers` (default 2); `--limit`; `--report` |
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
| `phase16_tables.py` | The LaTeX table of the results of Phase 16 (the paper's Table 10, `tab:fourth-results`): the counts of §1 and §2 of `phase16/summary.md`, "All" and by cell, computed again from the same records with the same threshold, with the median first-stage F and the number of runs in which the method is closer to the law than the sieve | `phase16/analysis.jsonl` | `paper/sections/fourth-results.tex` | none |
| `phase17.py` | The fifth evaluation, specified in its docstring before any of its data were drawn (README §12.16): the method, the check and the amended verdict of Phase 15, unchanged, on thirty-two new laws outside the class and the four textbook laws in seven cells (`CELLS`: `strong`, `D9`, `D7`, `D8`, `het`, `D2`, `strong8`), seeds 500 to 504. `--part laws` draws the thirty-two laws, eight from each of four families (it stops with "the laws are drawn once" if `laws.json` exists); `run` makes one plain search for each of the 1,420 runs (`phase14.search_task`), a distilled search as well for the 320 runs of `strong` and `D9` on the laws outside the class, and scores each run: with a distilled front by the scoring of Phase 12 (`phase12._safe`, the six candidate sets), without one as candidate set c (`phase14.score_task`); the fitted formula of every candidate is kept (`fitted`). A search and its scoring are interleaved over the workers; with a front already in `runs.jsonl` it scores without searching. `analyse` adds, without a search: the verdict of the report and the first-stage F from the scoring, `symiv.reduced_form.control_function_deviation` with its defaults, and the errors in the sample, on a fresh sample and for the derivative of the method, of the cross-validated sieve (`fit_sieve_iv`), of the penalized sieve (`phase14.fit_penalized_sieve`), of kernel IV (`symiv.baselines.npiv.fit_kiv`), of the control-function spline (`fit_cf_spline` in the script: 8 spline columns in log x, 5 in the first-stage residual) and of the selections of candidate sets b, e and a; the smallest error among the candidates of set c (`oracle`); and, for the runs that the report calls concordant, the verdict over the whole accepted set (`phase13_fullset.work`). `report` writes the summary, whose tables are fixed in the script, with the amended verdict at the threshold 0.10 (`THRESHOLD`); `count` prints the size of the design and writes nothing. `--trial` runs every 97th run of the design on a seed that the design does not use and writes to the git-ignored `phase17/trial/`; those runs are not used. At the end of `run` and of `analyse` the script stops its worker processes itself and exits (the function `finish`), as `phase16.py` does | `phase17/laws.json`; `phase17/runs.jsonl` (the saved fronts, for `run`), `arms.jsonl` (for `analyse` and `report`), `analysis.jsonl` (for `report`); it imports `phase12.py` and `phase14.py`, which read `phase12/laws.json` and `phase14/laws.json`; simulated samples | `phase17/laws.json`; `phase17/runs.jsonl`, `arms.jsonl`; `phase17/analysis.jsonl`; `phase17/summary.md` | `--part laws`, `run`, `analyse`, `report` or `count`; `--workers` (default 3); `--limit`; `--trial` |
| `phase17_size.py` | The size of the test behind the report at the true form, specified in its docstring and committed with the specification of Phase 17 (README §12.16). For each of the four textbook laws in eight designs (`CELLS`: D1, D1 with `het = 0.5`, D2, D5, D7 and D9 at n = 2,000; D1 and D7 at n = 8,000) and each of 500 samples, the constants of the law's own form are fitted by GMM as in the report (`fit_gmm`, bound 10) and the cap is computed from the residuals of that fit as in `identification_report`; then, for four variants (both guards, the cap alone, the envelope alone, neither), the Anderson–Rubin statistic at the true constants (`ar_statistic`) and the S statistic, its minimum over the constants (`s_statistic`). The work is done in 640 blocks of 25 samples, one row per block. `--part report` gives the share of samples in which each statistic exceeds the 95% point of χ²(K), by design and by design and law. No search; it reads no record | none (simulates) | `phase17/size.jsonl`; `phase17/size.md` | `--part run` or `report`; `--workers` (default 2; the original run used 1) |
| `phase17_sensitivity.py` | The output of the method with one tuning constant changed, specified in its docstring and committed with the specification of Phase 17 (README §12.16); no expectation is written down. For the 320 runs of Phase 17 on the laws outside the class in the cells `strong` and `D9`, the saved plain front with the eleven templates is scored again under eight variants: the default (K by the rule of the method, 13 at n = 2,000; w = 0.5; C = 10), K = 7, K = 26, w = 0, w = 0.25, w = 1, C = 5, C = 20. Each variant computes the pilot weight, the refit and score of every candidate, the selection, the identification report and the reduced-form check with the changed constant. `--part report` gives, by variant, the median error, the runs within 0.2 and 0.1 sd, the positive verdicts of the report and of the amended verdict with those within 0.2, and the runs in which the selected function is within 0.1 sd (of the law) of the one selected under the default. No search | `phase17/runs.jsonl` (with `phase17/laws.json`, through the import of `phase17.py`); simulated samples | `phase17/sensitivity.jsonl`; `phase17/sensitivity.md` | `--part run` or `report`; `--workers` (default 3); `--limit` |
| `phase17_enigh.py` | Functionals of the Engel curve of food at home on ENIGH 2022 across the accepted forms; specified in its docstring after the earlier results of the application had been seen, so not pre-specified (README §12.16). Four samples (all 32,007 households of the application, and three household compositions; a fourth composition has fewer than 1,500 households and is dropped), each without weights and with the survey's expansion factor in the moments, the quantiles and the bootstrap. `--part search` makes one plain search per composition (`phase6_engel.searches` settings, `random_state` 0); for all households the saved plain front of `phase10/enigh.json` is used. `--part analyse` runs `phase6_engel.run_one` with the plain front and the templates, clustered by sampling unit, the reduced-form check (unweighted), the formula confidence set with every form at its S minimizer, the functionals (the share at the 25th, 50th and 75th percentiles of expenditure, their difference, the elasticity at the same percentiles, the sign of the second derivative at the median) for the selected formula, the forms of the set, the Working–Leser line, the quadratic and the sieve curve, and a cluster bootstrap of the selected form's constants; it compares its unweighted run on all households with the saved selection of `phase12/apps_enigh.jsonl`. `--part report` writes the summary, with the timings at its end. Resumable: a finished search, analysis or bootstrap is kept unless `--redo` is given | `data/enigh2022.csv`; `phase10/enigh.json` (the saved front of all households); `phase12/apps_enigh.jsonl` (the saved selection and the formula of the larger candidate set); `phase17/enigh_use.json` (for `analyse` and `report`) | `phase17/enigh_use.json`; `phase17/enigh_use.md` | `--part search`, `analyse` or `report`; `--only` (samples); `--boot` (default 200); `--no-boot`; `--redo` |
| `phase17_tables.py` | The LaTeX tables of Phase 17. From `analysis.jsonl`, with the same counts as `phase17/summary.md` (the script checks the primary counts against that file): the results by cell (`tab:fifth-results`), the verdicts against the errors (`tab:fifth-verdicts`), the baselines (`tab:fifth-baselines`) and the outcomes by law (`tab:fifth-bylaw`); from `laws.json`, the thirty-two laws (`tab:fifth-laws`); the tables of `size.md` (`tab:fifth-size`) and of `sensitivity.md` (`tab:fifth-sens`, written only if that file exists) and the rows of the table of the ENIGH functionals from `enigh_use.md` (`tab:enigh-use`), read from those files and set in LaTeX | `phase17/laws.json`, `analysis.jsonl`, `summary.md`, `size.md`, `sensitivity.md`, `enigh_use.md` | `paper/sections/fifth-results.tex`, `fifth-verdicts.tex`, `fifth-baselines.tex`, `fifth-laws.tex`, `fifth-bylaw.tex`, `fifth-size.tex`, `fifth-sens.tex`, `fifth-enigh.tex` | none |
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
(the errors of the sieve-2SLS curve) and `secs`.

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
pytest                                     # expected: 95 passed, 3 deselected, in about 20 s
pytest -m julia                            # the two PySR tests, about a minute (the Julia loss equals the Python criterion; the front is SymPy)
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

Only Phase 6 (the Angrist–Krueger and Engel steps), Phase 10 (ENIGH and orange juice), the Phase 11 checks, calibrated simulation and orange-juice run, the Phase 12 steps on the applications (`phase12_enigh.py`, `phase12_apps.py`, `phase12_ak.py`) and the check of Phase 15 on ENIGH (`phase15_enigh.py`) read these files; every other step simulates its data.
`run_all` runs this command as its first step.

### 5.4 The full rerun

This is the replication: every search and every analysis, from an empty results directory.

1. Move the committed results aside (or delete them; `git checkout -- experiments` restores the tracked ones at any
   time):

   ```
   python replication/clear_results.py                       # lists the 153 files
   python replication/clear_results.py --move-to replication/reference    # or --yes to delete
   ```

2. Fetch the data (§5.3), unless the chain of step 3 is used, which does it.

3. Run the chain for Phases 2 to 17. `replication\run_all.cmd` (Windows) or `bash replication/run_all.sh` runs the
   steps below and those of the following steps in order with one process per step, about 62 hours for Phases 2 to 10,
   up to about 95 more for Phase 11, about 28 more for Phase 12, about 11 more for Phase 13, about 7 more for Phase 14, about 3.6 more for Phase 15, about 4.3 more for Phase 16 and about 34 more for Phase 17 (§3.3), writing logs to `experiments/phase4/logs/`:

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
   place. `phase12_tables.py` edits a source file of the paper: after a rerun of the searches the table rows change
   with the new fronts, and `git diff paper/sections/confirmatory.tex paper/sections/supp-first.tex` shows by how much.

9. Phase 13 reads the records of Phase 12 (`phase12/arms.jsonl`, `runs.jsonl`, `laws.json`) and draws the samples
   again from the seeds. Only `phase13_reruns.py` runs searches.

   ```
   python experiments/phase13_decomp.py                              # seconds; writes phase13/decomp.md (the supplement's Table S3)
   python experiments/phase13_band.py --workers 3                    # the band at the cross-validated J; about a minute
   python experiments/phase13_band.py --variant Jplus2 --workers 2   # J = min(J_cv + 2, 10); about a minute
   python experiments/phase13_band.py --variant J10 --workers 2      # J = 10; about a minute
   python experiments/phase13_band.py --report                       # writes phase13/band.md (the supplement's Table S6)
   python experiments/phase13_untrimmed.py --workers 2               # 688 reports again; 51 min
   python experiments/phase13_untrimmed.py --report                  # writes phase13/untrimmed.md
   python experiments/phase13_selfcheck.py --workers 2               # three fits of the selected form in 688 runs; minutes
   python experiments/phase13_selfcheck.py --report                  # writes phase13/selfcheck.md
   python experiments/phase13_poolreport.py --workers 2              # 688 reports for the pool; about 1 h 50 min
   python experiments/phase13_poolreport.py --report                 # writes phase13/poolreport.md
   python experiments/phase13_plainsr.py                             # about 2 min; writes phase13/plainsr.jsonl and plainsr.md (the supplement's Table S1)
   python experiments/phase13_formulaband.py --workers 2             # 688 bands from the formula confidence set; about 1 h
   python experiments/phase13_formulaband.py --report                # writes phase13/formulaband.md (the supplement's Table S7)
   python experiments/phase13_weight.py                              # seconds; writes phase13/weight.md
   python experiments/phase13_reruns.py --workers 2                  # SEARCH: 152 runs x 3 repetitions, each scored as the method; 3.2 h
   python experiments/phase13_reruns.py --report                     # writes phase13/reruns.md
   python experiments/phase13_fullset.py --workers 2                 # the whole accepted set in 688 runs; 1 h 38 min
   python experiments/phase13_fullset.py --report                    # writes phase13/fullset.md (the supplement's Table S2, `tab:conf-threshold`, is its §2b)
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
   The rows of the supplement's Tables S1 and S3 are copied from `plainsr.md` and `decomp.md` into
   `paper/sections/supp-first.tex` by hand, and so are the rows of its Table S2, the table of thresholds
   (`tab:conf-threshold`), from §2b of `fullset.md`. The rows of the two tables of the bands, Tables S6 and S7
   of the supplement, are copied from `band.md` and `formulaband.md` into `paper/sections/supp-bands.tex` by hand;
   the paper keeps paragraphs that summarize these analyses in `confirmatory.tex`. The numbers of the other Phase 13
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
   `phase14_tables.py` writes two source files of the paper from `laws.json` alone, so they do not change with the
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
   the paper, the table of the laws from `laws.json` and the table of the results from `analysis.jsonl`; the second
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
   `phase16_tables.py` writes one source file of the paper, the rows of the table of the results, from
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
   `phase17_tables.py` writes eight source files of the paper from `laws.json`, `analysis.jsonl`, `size.md`,
   `sensitivity.md` and `enigh_use.md`, so it comes last; all but the table of the laws and the table of the size
   study change with the searches.

14. Compare with the committed results: `git diff --stat`, then `git diff experiments/phase4/summary.md` and the
   other summaries. §5.7 says what to expect.

### 5.5 A check: recompute from the saved searches

This does not replace §5.4; it checks that the committed summaries follow from the committed searches, in about 11
hours (about 21 with the ENIGH reanalysis of Phase 10 and the Phase 11 re-analyses, about 24 more, summed over the runs, for the Phase 12 steps, about 8 more for the Phase 13 steps and up to about 6 (the scoring was not timed apart from the searches) more for the Phase 14 steps, and up to about 3.6 more for the Phase 15 steps at the end of the list, where the scoring was not timed apart from the searches either and the other steps take under two minutes) and without Julia. Because the scripts skip finished work, recomputing means either using a `--recompute` flag
or removing the output file first (the committed copy stays in git). The data files are needed only for the
steps on the applications: the Engel step, the ENIGH reanalysis of Phase 10, the Phase 11 and Phase 12 steps that
read them (the table of §4 names the files each script reads) and the last command of the list. Phases 2 and 3 saved no fronts, so for them only the reports are regenerated from the run records.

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
python experiments/phase15_tables.py                              # leaves the two tables of the paper unchanged
python experiments/phase15_exploration.py --workers 3             # 57 s; no search; overwrites exploration.jsonl and exploration.md; from phase12/arms.jsonl and phase14/arms.jsonl
python experiments/phase15_enigh.py                               # 28 s; no search; overwrites enigh_check.json and enigh_check.md; needs data/enigh2022.csv and phase12/apps_enigh.jsonl
del experiments\phase16\arms.jsonl experiments\phase16\analysis.jsonl
python experiments/phase16.py --part run --workers 3              # with runs.jsonl in place no search is made: the 384 saved fronts are scored again; at most the 4 h 18 min of the run with searches (not timed apart)
python experiments/phase16.py --part analyse --workers 3          # 47 s; no search
python experiments/phase16.py --part report
python experiments/phase16_tables.py                              # leaves the table of the paper unchanged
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
python experiments/phase17_tables.py                              # leaves the eight tables of the paper unchanged
```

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
after `[512/512]`, see step 11 of §5.4); the analysis, the report and the two tables of the paper follow from those
rows. That these steps rewrite the committed files exactly is expected and was not checked by a second run.
`phase15_exploration.py` reads `phase12/arms.jsonl` and `phase14/arms.jsonl`, and `phase15_enigh.py` reads
`phase12/apps_enigh.jsonl`, so they come after the Phase 12 and Phase 14 steps of this list, or use the committed
files; the exploration was run twice and gave byte-identical `exploration.jsonl` and `exploration.md` (its rows are
written in the order of the input, whatever the number of workers). Of Phase 16, the 384 searches belong to §5.4.
With `phase15/laws.json` and `phase16/runs.jsonl` in place and `phase16/arms.jsonl` removed, `--part run` makes no
search and scores the 384 saved fronts again; that scoring was not timed apart from the searches, so its cost is at
most the 4 h 18 min of the original run. The analysis (47 s), the report and the table of the paper follow from
those rows. That these steps rewrite the committed files exactly is expected and was not checked by a second run.
Of Phase 17, the 1,420 plain and 320 distilled searches belong to §5.4. With `phase17/laws.json` and
`phase17/runs.jsonl` in place and `phase17/arms.jsonl` removed, `--part run` makes no search and scores the saved
fronts again, the six candidate sets where a distilled front was saved; that scoring was not timed apart from the
searches, so its cost is at most the 15.0 h of the original run (its `secs` fields sum to 23.9 h over the runs,
with 3 workers). The analysis (8 h 23 min), the report and the tables of the paper follow from those rows. The size
study involves no search and no record and is recomputed whole; the sensitivity study is recomputed from the saved
fronts. Of the ENIGH study the three searches belong to §5.4; their fronts are saved in `enigh_use.json`, which
must stay in place, and `--part analyse --redo` computes the selections, the sets, the functionals and the
bootstrap again from them (`--redo` on `--part analyse` does not search; this was read in the script and not
tried). `laws.json` must stay in place: `--part laws` refuses to draw over it. That these steps rewrite the
committed files exactly is expected from their construction (seeded draws, no search) and was not checked by a
second run.

Expected outcome: the rows and the summaries are those committed, with these exceptions: the `seconds` fields of
`engel.json` and the "N s" at the end of the detail lines in `engel.md`; and the **row order** of the JSONL files
written by several workers (`identification.jsonl`, `inference.jsonl`, `split.jsonl`, `commonscale.jsonl`,
`hetero.jsonl`, the `analysis.jsonl` files, `arms.jsonl`, `inference.jsonl` and the `apps_*.jsonl` files of Phase 12, and the `band*.jsonl`, `untrimmed.jsonl`, `selfcheck.jsonl`, `poolreport.jsonl`, `formulaband.jsonl`, `reruns.jsonl`, `reruns_arms.jsonl`, `fullset.jsonl`, `conditions.jsonl`, `unguarded.jsonl` and `union.jsonl` files of Phase 13, and `arms.jsonl` and `analysis.jsonl` of Phase 14, of Phase 15, of Phase 16 and of Phase 17, with `size.jsonl` and `sensitivity.jsonl` of Phase 17), which differs from run to run while the rows are the same; and the `secs`, `seconds` and `task_seconds` fields of the Phase 12, Phase 13, Phase 14, Phase 15, Phase 16 and Phase 17 records (in `enigh_use.json` and in the section "Timings" of `enigh_use.md` as well), which are wall times, with the line "Median seconds per run" at the end of `phase13/formulaband.md` and of `phase13/fullset.md` and the line "Scoring time of the pooled set" at the end of `phase13/union.md`. §3.4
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
against 1 and 12 against 47 discordant pairs). The paper's method is the one decided on the committed runs,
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
of the paper written from `analysis.jsonl` reproduce in distribution. On the committed runs both primary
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

**Known to be fragile**: cells reported at 0% or 100% with 12 seeds can show one success or failure; the selected
formula in an application can change among near-duplicates (README §12.5 reports the picks together with the
confidence set for that reason).

### 5.8 Build the paper

The paper and the supplement refer to each other's sections, tables and results (package `xr-hyper`: `main.tex`
reads `supplement.aux` and `supplement.tex` reads `main.aux`), so each is compiled after the other's `.aux` file
exists. The build scripts do this: one pass of `pdflatex` on each, `bibtex` on each, then three more passes on each
in turn.

```
& paper\build.cmd          # Windows, from PowerShell at the repository root (MiKTeX); from cmd.exe: paper\build.cmd
bash paper/build.sh        # POSIX shells and Git Bash
```

Both write `paper/main.pdf` (69 pages) and `paper/supplement.pdf` (73 pages) and the log `paper/build.log`. The
scripts were written for MiKTeX on Windows and add a per-user MiKTeX installation to the path if `pdflatex` is not
already on it; any TeX distribution with `pdflatex`, `bibtex` and the packages of `paper/preamble.tex` should do,
which was not tried. On failure the scripts stop at the first error and name the logs. After a build, check that
the modification time of the two PDF files has changed before reading the result. `phase12_tables.py` writes the
rows of the tables of the first evaluation between markers in the sources of the paper (§4.2), `phase14_tables.py` writes
`paper/sections/second-laws.tex` and `second-newlaws.tex` (and the result tables `second-results.tex`,
`second-secondary.tex` and `second-new.tex`), `phase15_tables.py` writes
`paper/sections/third-laws.tex` and `third-results.tex`, `phase16_tables.py` writes
`paper/sections/fourth-results.tex`, and `phase17_tables.py` writes the eight files `paper/sections/fifth-*.tex`,
so the paper is built after them; the figure
`paper/figures/enigh_food.pdf` is written by `phase11_checks.py --part figure`. Commit hashes in the sources are
written with the macro `\commit` of `paper/preamble.tex`; `paper/make_review_copies.py` writes the sources of the
anonymous review copies, in which that macro prints no hash (§4.2).

---

## 6. Tables and figures: where each one comes from

README §12 quotes the summaries; the summaries are written from the run records; the records are written by the
search and analysis scripts. Section numbers refer to the Markdown files unless a row says "the paper" (`paper/main.tex`)
or "the supplement" (`paper/supplement.tex`, numbered with an S). The sections of the paper and of the supplement
quote the same summaries as the README sections named in each row; §6.1 lists the tables and figures of both
documents by their numbers there, and §6.2 the numbering of their results. Selection rule: the rows for
README §12.1 and §12.2 use the two-step statistic with BIC and no structure term (`OLD_RULE`); the rerun of those
two experiments (README §12.10; Tables S18 and S19 of the supplement) reports that rule and the pilot robust weight side by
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
| README §12.7, table "Runs, Statistic, BIC, BIC + structure, …" and the paired counts; the supplement's Table S22 ("Form recovery under five selection statistics", `tab:statistic`); THEORY §7.1, the versions of the statistic on the same candidates | `phase8_commonscale.py --report` → `phase8/summary.md` §1 (check against Phase 4), §2 (the four groups of runs), §3–§5 (by candidate set, by cell, n-scaling cells), §6 (the sieve scale) | `phase8/commonscale.jsonl` ← `phase8_commonscale.py --workers 8` (1 h 46 min on 8 workers, resumable) | Phase 4 fronts with n ≤ 10,000; `phase4/analysis.jsonl` for §1 |
| README §12.7, tables by h (heteroskedastic errors); the heteroskedastic design in the supplement's Table S22; THEORY §7.1 | `phase8_hetero.py --part report` → `phase8/hetero.md` | `phase8/hetero.jsonl` ← `--part analyze`. The paired counts between statistics quoted in README §12.7 and THEORY §7.1 are not printed in `hetero.md`; they are counts over the rows of `hetero.jsonl` (per run, which statistic's BIC + structure selection has the true form) | `phase8/runs-hetero.jsonl` ← `--part search --limit 360` |
| README §12.7, point 5 (table of λ₋ / λ₊ / ratio by h); the supplement's paragraph on the measured event of the finite-sample bound for the pilot weight, in its Section S10.4 (`sec:mc-statistic`); THEORY §7.1 (the bullet on the measured event), the remark after Corollary 2.5 and §8 | `phase8_sandwich.py` → `phase8/sandwich.md`: the "all" rows of the sections on the pilot weight against its limit, the true errors and the second moment of the instruments; "in no run" is the column "Runs inside [0.67, 1.50]"; the range 0.13–0.88 is in the last section (h = 0, power law) | `phase8/sandwich.jsonl` ← the same command | simulated: seeds 0–29 of the 12 cells of the heteroskedastic design, and a population sample of 10⁶ draws per cell |
| README §12.4, §12.5 and §12.7, comparisons with the two-step selection ("4%" and "every weak-instrument run" for the diagnostic; the planted line on synthetic Engel data) | the summaries of the earlier analysis, which are in git history only: `git show 868b48b:experiments/phase5/summary.md` and `git show 868b48b:experiments/phase6/engel_synthetic.md` (the last commit with the two-step results) | | |
| README §12.8, every table and bullet; the supplement's Section S9 ("Development experiments", `sec:mc`) | `phase9.py --part report` → `phase9/summary.md` §1–4 (the comparison with §12.4 on the 256 common runs also reads `phase5/identification.jsonl`) | `phase9/analysis.jsonl` ← `--part analyze` | `phase9/runs-*.jsonl` ← `--part search`; `phase4/runs-*.jsonl` (breadth grid) |
| README §12.9, the ENIGH table and bullets; the supplement's Table S28 (`tab:enigh`) and Section S11.2 ("Engel curves on a larger survey", `sec:enigh`); the columns of the paper's Table 15 (`tab:enigh-main`) on the pool and on the two textbook forms | `phase10_enigh.py` → `phase10/enigh.md`, `enigh.json`; the hold-out paragraph ← `--holdout` → `enigh_holdout.md`, `enigh_holdout.json` | | `data/enigh2022.csv` |
| README §12.9, the orange-juice bullets; the supplement's Section S11.4 ("The shape of a demand curve when the instrument varies by week", `sec:oj`) | `phase10_oj.py --part report` → `phase10/summary.md` ← `runs.jsonl`, `independence.jsonl` | | `data/orangejuice_yx.csv` |
| README §12.10, the checks of the tests and of the selection; the paper's Figure 1 and the supplement's Figure S3 (one file, drawn again after `phase12_apps.py`, with the method's selection) and, in the supplement's Sections S11.2 and S11.4, the corrected hold-out statistics and the paragraphs on the critical value, the optimizer and the penalty | `phase11_checks.py --part report` → `phase11/checks.md` §1–5, `checks.json`; the figure ← `--part figure` → `paper/figures/enigh_food.pdf` | `phase11/parts/*.json` ← the other parts | `phase10/enigh.json`, `enigh_holdout.json`, `runs.jsonl`; `data/enigh2022.csv`, `data/orangejuice_yx.csv` |
| README §12.10, the table of candidate sets and its four points; the supplement's Table S26 (`tab:arms`) and Section S10.10 ("The sources of candidates under the final rule", `sec:mc-arms`); the Wilson intervals in the supplement's Tables S12 to S14 | `phase11_arms.py --part report` → `phase11/arms.md` §1 (arms: §1.2–1.5 rates, §1.6 paired counts, §1.7 the S test of the templates-only pick), §2 (intervals) and §3 (the templates with a specification test in place of the criterion: README's point 5 and the fourth comparison of Section S10.10) | `phase11/arms.jsonl` ← `--part compute` | the saved searches of Phase 9 (`phase9/runs-*.jsonl` and the Phase 4 breadth and headline fronts) |
| README §12.10, the calibrated simulation; the supplement's Table S31 (`tab:enigh-sim`) and Section S11.3 ("A simulation calibrated to the survey", `sec:enigh-sim`) | `phase11_calibrated.py --report` → `phase11/calibrated.md` (Part A: the two rejection tables and the distribution of the statistics; Part B: the table by planted law and the list of runs). The counts that place the application's statistics among the replications (2, 128, 229, 1 and 0 of 500) and the statistic of c − log x on the survey (62.0) are not printed there; they are computed from `calibrated-A.jsonl` and from the data with the functions of the script | `phase11/calibrated-A.jsonl`, `calibrated-B.jsonl`, `population.json` ← `--part A`, `--part B` | `data/enigh2022.csv`, `phase10/enigh.json` |
| README §12.10, the first two experiments run again | `phase11_rerun_report.py` → `phase11/rerun.md` §1 (the two rules on the same candidates), §2 and §3 (the tables of README §12.1 and §12.2 under both rules), §4 (the rerun against the original runs under the old rule) | | `phase11/rerun-p2-*.jsonl`, `rerun-p3-*.jsonl` ← `phase11_rerun.py`; `phase2/runs.jsonl`, `phase3/runs-*.jsonl` |
| README §12.10, the second run of the orange-juice application and the exact count for the BIC term with the logarithm of the number of weeks | `phase11_oj.py --part report` → `phase11/oj.md` §1 (against the first run), §2 (the two BIC terms), §3 (the S tests with K and K − p) | `phase11/oj.jsonl` ← `--part run`; `phase10/runs.jsonl` | `data/orangejuice_yx.csv` |
| README §12.11, "Recovery of the form", "By law", the error table, the verdict table and their bullets; the paper's Section 5 ("Evaluation", `sec:conf`) with its Tables 4, 5 and 6 (`tab:conf-error`, `tab:conf-verdict`, `tab:conf-recovery`), the supplement's Table S4 (by law, `tab:conf-laws`, in its Section S5.11), and the figures of the paper's abstract, introduction and conclusion | `phase12.py --part report` (`phase12_report.py`) → `phase12/summary.md` §1 (the random laws), §2 (recovery by group, design and law, with the paired tests), §3 (two regressors), §4 (exact form; coverage), §5 (errors), §6 (the menu with a test), §7 (the report), §8 (times and candidates). The rows that split the laws of the menu by instrument strength, the column "within 0.2 sd" and the counts of the first-stage-F comparison are not in `summary.md`: `phase12_tables.py` computes them from the same records and writes them into the paper (`phase12/facts.json` has the counts quoted in the text) | `phase12/arms.jsonl` ← `phase12.py --part compute` | `phase12/runs.jsonl` ← `--part search`; `phase12/laws.json` ← `--part laws` |
| README §12.11, the decision; the paper's Section 5.1 (what was fixed in advance, with the rule) and Section 5.4 (the form, with the outcome of the rule) | `phase12/DECISION.md`: the rule, committed before the results (`4d5e124`), and the section "Outcome", added after them | `phase12/summary.md` §2 and §3 | same |
| README §12.11, inference without assuming the selected form; the supplement's Section S5.12 (`sec:conf-inference`) with its Table S5 (`tab:conf-inference`), and the paragraph "Intervals" that summarizes it in the paper's Section 5.5 | `phase12_inference.py --report` → `phase12/inference.md`; the rows by instrument strength are added by `phase12_tables.py`; the coverage for the law's own form ← `phase12_oracle.py` → `phase12/oracle.md` | `phase12/inference.jsonl` ← `phase12_inference.py` | `phase12/arms.jsonl` (the selected formula of each run); simulated samples, seed + 100,000 |
| README §12.11, food at home across instrument sets and household sizes; the supplement's Table S30 (`tab:enigh-bases`) | `phase12_enigh.py` → `phase12/enigh_bases.md`, `enigh_bases.json` | | `phase10/enigh.json` (the saved candidates), `data/enigh2022.csv` |
| README §12.11, the applications selected again; the paper's Section 9 with Table 15 (the method's selections and verdicts, `tab:enigh-main`); in the supplement, Table S29 (`tab:enigh-method`) and the sentences on "the candidates of the method" in Sections S11.1 to S11.5 | `phase12_apps.py --part report` → `phase12/apps.md` §1 (FES), §2 (ENIGH, with the full-sample food-at-home selection in full and the hold-out check), §3 (orange juice), §4 (Angrist–Krueger from the saved selection), §5 (the calibrated simulation); the second Angrist–Krueger run ← `phase12_ak.py` → `phase12/ak_method.md` | `phase12/apps_*.jsonl` ← `--part run`; `phase12/ak_method.json`, `ak_method_front.json` | `phase6/engel.json`, `phase6/ak.json`, `phase10/enigh.json`, `enigh_holdout.json`, `phase11/checks.json`, `phase11/oj.jsonl`, `calibrated-B.jsonl`; the four data files |
| README §12.12, the three outcomes kept apart; the supplement's Table S3 (`tab:conf-decomp`) in its Section S5.8 (`sec:supp-first-decomp`) | `phase13_decomp.py` → `phase13/decomp.md` (the table and the four counts below it). The rows of the supplement's table are copied from this file by hand | | `phase12/arms.jsonl` |
| README §12.12, the band; the supplement's Section S6 ("Two bands for the function in the first evaluation", `sec:conf-band`, `paper/sections/supp-bands.tex`) and Table S6 (`tab:conf-band`); the paragraph "Bands" that summarizes the section at the end of the paper's Section 5.5 (`paper/sections/confirmatory.tex`) | `phase13_band.py --report` → `phase13/band.md` §1 (coverage of the law), §2 (widths and errors), §3 and §4 (the selected formulas and the band), §5 (the band at a larger J: the two variants). The rows of the supplement's table are copied from this file by hand | `phase13/band.jsonl`, `band_Jplus2.jsonl`, `band_J10.jsonl` ← `phase13_band.py`, `--variant Jplus2`, `--variant J10` | `phase12/arms.jsonl` (the selected formulas and verdicts); simulated samples |
| README §12.12, the verdict with the untrimmed distance; the supplement's Section S5.4 ("The verdict without trimming", `sec:supp-first-untrimmed`), the first of the "Three recomputations of the verdict" in the paper's Section 5.3, and the paper's Section 3.4, where it says that the simulations report the untrimmed error next to the trimmed one | `phase13_untrimmed.py --report` → `phase13/untrimmed.md` §1 (the two verdicts), §2 and §3 (each against the truth), §4 (the 89 runs that change, by design), §5 (by group), §6 (the parts of the verdict) | `phase13/untrimmed.jsonl` ← `phase13_untrimmed.py --workers 2` | `phase12/arms.jsonl`; simulated samples |
| README §12.12, the selected form against its own fits; the entry of the paper's Table 1 (`tab:departures`, row "Agreement") that the reference refit is at most 0.07 from the S-minimizing fit of the selected form and at most 0.08 from the scored fit in the 371 concordant runs | `phase13_selfcheck.py --report` → `phase13/selfcheck.md` (the rows "Concordant, trimmed" of its two tables: largest distances 0.066 and 0.074) | `phase13/selfcheck.jsonl` ← `phase13_selfcheck.py --workers 2` | `phase12/arms.jsonl`; simulated samples |
| README §12.12, the report for the pool; the supplement's Section S5.10 (`sec:supp-first-poolreport`) and the paragraph "The report with the larger candidate set" that summarizes it in the paper's Section 5.4 | `phase13_poolreport.py --report` → `phase13/poolreport.md` §1 (trimmed distance), §2 (untrimmed), §3 (against the method's verdict; the numbers of candidates). The method's median of 19 candidates is in `phase12/summary.md` §8 | `phase13/poolreport.jsonl` ← `phase13_poolreport.py --workers 2` | `phase12/arms.jsonl`; simulated samples |
| README §12.12, the squared-error search with its own pick; the supplement's Table S1 (`tab:conf-plainsr`) in its Section S5.2 (`sec:supp-first-plainsr`), and the paragraph "Symbolic regression without instruments" that summarizes it in the paper's Section 5.2 | `phase13_plainsr.py` → `phase13/plainsr.md`. The rows of the supplement's table are copied from this file by hand | `phase13/plainsr.jsonl` ← the same run of the script | `phase12/runs.jsonl` (`fronts.plain.pick`), `phase12/arms.jsonl`; simulated samples |
| README §12.12, the band from the formula confidence set; the supplement's Table S7 (`tab:conf-formulaband`) and the text on it in its Section S6; the same paragraph of the paper's Section 5.5 | `phase13_formulaband.py --report` → `phase13/formulaband.md`. The rows of the supplement's table are copied from this file by hand | `phase13/formulaband.jsonl` ← `phase13_formulaband.py --workers 2` | `phase12/arms.jsonl`; simulated samples |
| README §12.12, other weights of the structure term; the paragraph "Criterion" of the paper's Section 4.1 | `phase13_weight.py` → `phase13/weight.md` | | `phase12/arms.jsonl` |
| README §12.12, the search repeated; the supplement's Section S5.13 ("Repetitions of the search", `sec:conf-reruns`) and the paragraph of the same name that summarizes it in the paper's Section 5.5 | `phase13_reruns.py --report` → `phase13/reruns.md`. The two earlier measurements quoted in the supplement's section: `phase11/rerun.md` §4 and §5 (the searches of 300 runs made twice) and `phase11/oj.md` §1 (the 22 orange-juice runs made twice) | `phase13/reruns.jsonl`, `reruns_arms.jsonl` ← `phase13_reruns.py --workers 2` | `phase12/arms.jsonl` (repetition 0); simulated samples |
| README §12.12, the verdict over the whole accepted set; the supplement's Section S5.5 (`sec:supp-first-fullset`) with its Table S2, the table of thresholds (`tab:conf-threshold`), and the second of the "Three recomputations of the verdict" in the paper's Section 5.3 (`sec:conf-verdict`) | `phase13_fullset.py --report` → `phase13/fullset.md` §1 (the two verdicts, each against the truth, the reasons and the groups of runs), §2 (the event of the guarantee), §2b (the thresholds: the supplement's table, whose rows are copied from this file by hand), §2c (concordant runs with one accepted form), §3 (the grid benchmark) | `phase13/fullset.jsonl` ← `phase13_fullset.py --workers 2` | `phase12/arms.jsonl`; simulated samples |
| README §12.12, the conditions of the theory on the runs; the measurements quoted in the paper's Table 1 (`tab:departures`); the report without the guards in the supplement's Section S5.6 (`sec:supp-first-guards`), the third of the "Three recomputations of the verdict" in the paper's Section 5.3; the rates by law in the supplement's Section S5.3 | `phase13_conditions.py --report` → `phase13/conditions.md` §1 (the pilot weight), §2 (poles and the envelope), §3 (oracle starts), §4 (the unguarded report), §5 (by law and with one law left out) | `phase13/conditions.jsonl` ← `--part conditions`; `phase13/unguarded.jsonl` ← `--part unguarded`; §5 from `phase12/arms.jsonl` | `phase12/arms.jsonl`; simulated samples |
| README §12.12, each guard removed alone; the numbers on it in the supplement's Section S5.6 | `phase13_guards.py` → `phase13/guards.md` | | `phase13/unguarded.jsonl`, `phase12/arms.jsonl`; simulated samples |
| README §12.12, the candidates of four searches pooled; the last paragraph of the supplement's Section S5.13 and the last sentence of the paragraph "Repetitions of the search" in the paper's Section 5.5 | `phase13_union.py --report` → `phase13/union.md` | `phase13/union.jsonl` ← `phase13_union.py --workers 2` | `phase12/runs.jsonl`, `phase13/reruns.jsonl` (the fronts); `phase12/arms.jsonl`, `phase13/reruns_arms.jsonl`; simulated samples |
| README §12.13, the second evaluation; the paper's Section 6 (`paper/sections/second.tex`, `sec:second`) and the supplement's Section S7 (`paper/sections/supp-second.tex`, `sec:supp-second`); its result tables, Table 8 of the paper (`tab:second-results`) and Tables S8 and S9 of the supplement (`tab:second-secondary`, `tab:second-new`) ← `phase14_tables.py` → `paper/sections/second-results.tex`, `second-secondary.tex`, `second-new.tex`, from `phase14/analysis.jsonl` | `phase14.py --part report` → `phase14/summary.md`; the two tables of the laws, Table 7 of the paper (`tab:second-laws`) and Table S32 of the supplement (`tab:second-newlaws`) ← `phase14_tables.py` → `paper/sections/second-laws.tex`, `second-newlaws.tex` | `phase14/arms.jsonl` ← `--part run`; `phase14/analysis.jsonl` ← `--part analyse` | `phase14/runs.jsonl` ← `--part run`; `phase14/laws.json` ← `--part laws` |
| README §12.14, the third evaluation: the primary outcomes, the textbook laws, the method against the sieve, the amendment with the Wald test, the expectations; the paper's Sections 7.1 to 7.3 (`paper/sections/third.tex`, `sec:third`) and its Table 9 (`tab:third-results`) ← `phase15_tables.py` → `paper/sections/third-results.tex`, from `phase15/analysis.jsonl` | `phase15.py --part report` → `phase15/summary.md` §1 (laws outside the class, by setting and by law), §2 (the textbook laws, with the runs in which the form is recovered), §3 (the method against the sieve), §4 (the Wald test in place of the threshold), §5 (the laws); the table of the laws, Table S33 of the supplement (`tab:third-laws`) ← `phase15_tables.py` → `paper/sections/third-laws.tex`, from `phase15/laws.json`. The table of the expectations in README §12.14 is assembled from §1 to §3; the shares 98 of 155 and "7 of 96" are counts of §1 | `phase15/analysis.jsonl` ← `--part analyse` | `phase15/arms.jsonl`, `runs.jsonl` ← `--part run`; `phase15/laws.json` ← `--part laws`; simulated samples |
| README §12.14, how the rule was chosen (the table of the earlier runs); the counts of the exploration quoted in the paper's Section 7.1 (`sec:third-check`, in `third.tex`), in README §11 and in the docstring of `phase15.py` | `phase15_exploration.py` → `phase15/exploration.md` (the rows "report alone" and "deviation <= 0.10" of its first table; the Wald test in the rows "Wald test, p >= 0.05" and in its second table) | `phase15/exploration.jsonl` ← the same run of the script | `phase12/arms.jsonl`, `phase14/arms.jsonl`; simulated samples |
| README §12.14, the check on the Engel curves of ENIGH 2022; the paragraph on the reduced-form check in the paper's Section 9.2 (`paper/sections/applications-main.tex`) | `phase15_enigh.py` → `phase15/enigh_check.md` (the table of the 24 cells and the two counts below it) | `phase15/enigh_check.json` ← the same run of the script | `phase12/apps_enigh.jsonl`; `data/enigh2022.csv` |
| README §12.15, the fourth evaluation: the primary outcome by cell and by law, the textbook laws, the first-stage F and the method against the sieve, the expectations; the paper's Section 7.4 (`sec:fourth`, in `paper/sections/third.tex`) and its Table 10 (`tab:fourth-results`) ← `phase16_tables.py` → `paper/sections/fourth-results.tex`, from `phase16/analysis.jsonl`; the sums over the third and the fourth evaluation in README §12.15 and in the paper's Section 7.5 (`sec:third-summary`) | `phase16.py --part report` → `phase16/summary.md` §1 (laws outside the class, by cell and by law), §2 (the textbook laws), §3 (the first-stage F and the method against the sieve). The table of the expectations in README §12.15 is assembled from §1 and §2. Not printed in the summary, and counted over the rows of `phase16/analysis.jsonl` (README §12.15 marks each): the three runs with a wrong amended verdict, with their errors and deviations; the form recovered in the 21 concordant textbook runs of `het8` and the 6 of the 7 kept there that are on the power law; the method closer than the sieve in 85 of the 96 textbook runs (also in the paper's table); the amended verdict at the thresholds 0.05, 0.15 and 0.20. The sums with the third evaluation (154, 148, 297, 225, 72, 66, 77, 69) add the "All" and setting rows of §1 of `phase15/summary.md` and of `phase16/summary.md`; no script prints them | `phase16/analysis.jsonl` ← `--part analyse` | `phase16/arms.jsonl`, `runs.jsonl` ← `--part run`; `phase15/laws.json`; simulated samples |
| README §12.16, the fifth evaluation: the primary outcomes (P1 and P2), the tables by cell, by family and by law, the verdicts against the errors, the textbook laws, the whole-set verdict, the baselines, the candidate sets, the second search, the first-stage F, the expectations; the paper's Section 8 (`sec:fifth`, `paper/sections/fifth.tex`) and the supplement's Section S8 (`sec:supp-fifth`, `paper/sections/supp-fifth.tex`), with their tables ← `phase17_tables.py` (§6.1) | `phase17.py --part report` → `phase17/summary.md` §1 (P1 and P2), §2 (verdicts against errors, all cells and by cell), §3 (by cell, by family, by law; the cost where the condition holds and where it fails), §4 (the whole accepted set), §5 (the textbook laws), §6 (the baselines: in the sample, on a fresh sample, the derivative), §7 (the candidate sets and the best candidate), §8 (the second search), §9 (the first-stage F). The table of the expectations in README §12.16 is assembled from §1, §3, §5, §6 and §8. Not printed in the summary, and counted over the rows of `phase17/analysis.jsonl` (README §12.16 marks each): the wrong amended verdicts by law (21 on `p17_bump_7`, 6 on `p17_bump_2`) and by cell, with the range of their errors; the laws for which every amended verdict is right (15) and for which none is (5); the three wrong amended verdicts on the kink law; the amended verdict at the thresholds 0.05, 0.15 and 0.20. The counts with "the baseline closer" (518, 114, 107, 635) are the complements of the summary's counts of the method closer, there being no ties | `phase17/analysis.jsonl` ← `--part analyse` | `phase17/arms.jsonl`, `runs.jsonl` ← `--part run`; `phase17/laws.json` ← `--part laws`; simulated samples |
| README §12.16, the size of the test behind the report; the paper's Section 8.5 (`sec:fifth-size`) and its Table 14 (`tab:fifth-size`) | `phase17_size.py --part report` → `phase17/size.md` (the table by design, the four laws pooled; the table by design and law) | `phase17/size.jsonl` ← `--part run` | simulated samples; no record |
| README §12.16, three tuning constants; the paragraph "Three tuning constants" of the paper's Section 8.5 (`sec:fifth-size`) and the supplement's Section S8.3 (`sec:supp-fifth-sens`) with its Table S11 (`tab:fifth-sens`) | `phase17_sensitivity.py --part report` → `phase17/sensitivity.md` (one table, a row per variant). The ranges quoted in the text and the counts of runs more than 0.1 sd from the default (320 minus the last column) are read from that table | `phase17/sensitivity.jsonl` ← `--part run` | `phase17/runs.jsonl` (the saved fronts); simulated samples |
| README §12.16, the functionals of the Engel curve of food at home on ENIGH 2022; the paper's Section 9.3 (`sec:apps-use`, `paper/sections/applications-main.tex`) and its Table 16 (`tab:enigh-use`) | `phase17_enigh.py --part report` → `phase17/enigh_use.md` ("Samples" with the comparison with the saved selection, "Selection, verdict and set", "Functionals" by sample, "Summary", "Timings") | `phase17/enigh_use.json` ← `--part search` and `--part analyse` | `data/enigh2022.csv`; `phase10/enigh.json`; `phase12/apps_enigh.jsonl` |
| README §11 and §12 headline sentences ("96–100% at n = 5000", "97% of the weak-instrument runs", "630 runs", …) | the same summaries | | |


### 6.1 The tables and figures of the paper and of the supplement

The paper (`paper/main.tex`) reports the confirmatory evaluation in its Section 5 ("Evaluation"), with a summary of
the analyses added to it, the second evaluation in its Section 6, the third and the fourth in its Section 7
(Sections 7.1 to 7.3 the third, Section 7.4 the fourth, Section 7.5 what the two establish), the fifth in its
Section 8 (`sec:fifth`, `paper/sections/fifth.tex`) and the applications in brief in its Section 9 (`sec:apps-main`). The supplement (`paper/supplement.tex`) has the remarks and discussion that go with the
results of the paper (Section S1, `paper/sections/supp-theory-main.tex`) and further theory with its proofs
(Sections S2 to S4); the analyses of the first evaluation made after its results were read, with the table by law
and the interval experiment (Section S5, `paper/sections/supp-first.tex`); the two bands for the function of the
first evaluation (Section S6, `paper/sections/supp-bands.tex`); the secondary outcomes of the second evaluation
and its thirty new laws (Section S7, `paper/sections/supp-second.tex`); further results of the fifth evaluation
(Section S8, `paper/sections/supp-fifth.tex`); the experiments on which the method was
developed: the evaluation of the four sources pooled (Section S9) and the comparisons that led to the components
(Section S10), which is not the order of the phases; the applications in full (Section S11); and additional tables
(Section S12). Sections S1, S5 and S7 hold material that earlier versions had in the paper: the tables that were
Tables 5, 7, 9, 10 and 11 of the paper (`tab:conf-plainsr`, `tab:conf-threshold`, `tab:conf-decomp`,
`tab:conf-laws`, `tab:conf-inference`) are Tables S1 to S5, and those that were its Tables 14 and 15
(`tab:second-secondary`, `tab:second-new`) are Tables S8 and S9. The labels did not change; the numbers did, in both
documents. Each table and figure of both documents, by its printed number and its LaTeX label:

**The paper**

| In the paper | Summary file that holds its numbers | README section |
|---|---|---|
| Table 1 (departures of the procedure as run from the idealized one, `tab:departures`, in Section 3.6) | a list, with references to the sections where each difference is measured. The measurements it quotes: the pilot weight, poles and the envelope, and the starts from the true constants from `phase13_conditions.py --report` → `phase13/conditions.md` §1 to §3; the distances of the scored fit and of the S-minimizing fit of the selected form from the reference function (0.07 and 0.08 in the 371 concordant runs) from `phase13_selfcheck.py --report` → `phase13/selfcheck.md` | §12.12 |
| Table 2 (designs, `tab:designs`), Table 3 (laws, `tab:laws`) | definitions: `src/symiv/dgp/designs.py` (D1–D9) and `src/symiv/dgp/laws.py` (the laws, the held-out ones included); `experiments/phase9.py` names the held-out designs and laws (`HELD_DESIGNS`, `HELD_LAWS`); the number of constants of each law is `law.recovery_constants`; the random laws: `phase12/laws.json` | §8.1, §12.8, §12.11 |
| Section 4.1 (`sec:impl-criteria`), the paragraph "Criterion": recovery of the form at weights 0, 0.25, 0.5, 1 and 2 of the structure term | `phase13_weight.py` → `phase13/weight.md` | §12.12 |
| Table 4 (error of the selected function, `tab:conf-error`) and the text of Section 5.2 | written by `phase12_tables.py` from `phase12/arms.jsonl`; `phase12/summary.md` §5, where the laws of the menu are split by design and not by instrument strength | §12.11 |
| Section 5.2, the paragraph "Symbolic regression without instruments": a summary of the supplement's Section S5.2 and Table S1, below | `phase13_plainsr.py` → `phase13/plainsr.md` | §12.12 |
| Table 5 (the verdict against the truth, `tab:conf-verdict`) and the text of Section 5.3 | written by `phase12_tables.py` from `phase12/arms.jsonl`; `phase12/summary.md` §7 for every column except "within 0.2 sd"; `phase12/facts.json` for the verdicts by design | §12.11 |
| Section 5.3, the paragraph "Three recomputations of the verdict": summaries of the supplement's Sections S5.4 (no trimming), S5.5 (the whole accepted set) and S5.6 (without the guards), below | `phase13/untrimmed.md` §1 and §3; `phase13/fullset.md` §1; `phase13/conditions.md` §4; the numbers are copied into the paper's source (`paper/sections/confirmatory.tex`) by hand | §12.12 |
| Table 6 (recovery by candidate set, `tab:conf-recovery`) and the text of Section 5.4 | written by `phase12_tables.py` from `phase12/arms.jsonl`; the same counts are in `phase12/summary.md` §2 ("By group") and §3; the paired tests in §2; the menu with a test in §6; the median number of candidates in §8; the rule and its outcome: `phase12/DECISION.md` | §12.11 |
| Section 5.4, the paragraph "The report with the larger candidate set": a summary of the supplement's Section S5.10 | `phase13_poolreport.py --report` → `phase13/poolreport.md`; the method's median of 19 candidates: `phase12/summary.md` §8 | §12.12, §12.11 |
| Section 5.5 (`sec:conf-further`), the paragraph "Intervals": a summary of the supplement's Section S5.12 and Table S5, below | `phase12/inference.md`; `phase12/oracle.md` | §12.11 |
| Section 5.5, the paragraph "Bands": a summary of the two bands for the function, whose section and tables are in the supplement (Section S6, Tables S6 and S7, below) | `phase13/band.md` and `phase13/formulaband.md`; the numbers are copied into the paper's source (`paper/sections/confirmatory.tex`) by hand | §12.12 |
| Section 5.5, the paragraph "Repetitions of the search": a summary of the supplement's Section S5.13, below, with the four searches pooled in its last sentence | `phase13_reruns.py --report` → `phase13/reruns.md`; `phase13_union.py --report` → `phase13/union.md` | §12.12 |
| Section 6, the second evaluation (`paper/sections/second.tex`, `sec:second`): Table 7 (its laws outside the class, `tab:second-laws`) ← `phase14_tables.py` → `paper/sections/second-laws.tex`, from `phase14/laws.json`; Table 8 (the primary outcomes, `tab:second-results`) ← `phase14_tables.py` → `paper/sections/second-results.tex`, from `phase14/analysis.jsonl`. The tables of the secondary outcomes and of the thirty new laws inside the class are Tables S8 and S9 of the supplement, and the table that lists those thirty laws is its Table S32 | `phase14.py --part report` → `phase14/summary.md` | §12.13 |
| Sections 7.1 to 7.3, the third evaluation (`paper/sections/third.tex`, `sec:third`, whose section is titled "Third and fourth evaluations: the report with a reduced-form check"): Table 9 (the report alone and the amended verdict, `tab:third-results`) ← `phase15_tables.py` → `paper/sections/third-results.tex`, from `phase15/analysis.jsonl`; the first block heading of the table is in `third.tex`. The table of its laws is Table S33 of the supplement | `phase15.py --part report` → `phase15/summary.md` §1, §2 and §4 for the table; §3 for the comparison with the sieve in the text | §12.14 |
| Section 7.1 (`sec:third-check`), the paragraph "Where the rule comes from": the counts of the exploration on the runs of the first two evaluations | `phase15_exploration.py` → `phase15/exploration.md`, from `phase15/exploration.jsonl`; the numbers are copied into the paper's source by hand | §12.14 |
| Section 7.4, the fourth evaluation (`sec:fourth`, in `third.tex`): Table 10 (the report alone and the amended verdict by cell, with the median first-stage F and the runs in which the method is closer than the sieve, `tab:fourth-results`) ← `phase16_tables.py` → `paper/sections/fourth-results.tex`, from `phase16/analysis.jsonl`; the header and the first block heading of the table are in `third.tex` | `phase16.py --part report` → `phase16/summary.md` §1 and §2 for the table and the text; §3 for the first-stage F and the comparison with the sieve. Not in the summary, and computed from `phase16/analysis.jsonl` without a committed script: the errors and deviations of the three wrong verdicts that remain, the exact interval for 50 of 53, the count of the power law among the verdicts kept under the heteroskedastic error, and the paragraph "The threshold" (the amended verdict at 0.05, 0.15 and 0.20); the numbers of the text are copied into the paper's source by hand | §12.15 |
| Section 7.5 ("What the two evaluations establish", `sec:third-summary`): the third and the fourth evaluation together (148 of 154), and the positive verdicts of the report alone in the second, third and fourth | sums of `phase15/summary.md` §1 and `phase16/summary.md` §1 (98 of 101 and 50 of 53), made after both were read; the shares of the report alone from those two files and `phase14/summary.md`; no script prints the sums | §12.13, §12.14, §12.15 |
| Section 8, the fifth evaluation (`sec:fifth`, `paper/sections/fifth.tex`; its subsections, Sections 8.1 to 8.6, are `sec:fifth-design`, `sec:fifth-results`, `sec:fifth-baselines`, `sec:fifth-sets`, `sec:fifth-size` and `sec:fifth-summary`): Table 11 (`tab:fifth-results`: the report alone and the amended verdict by cell, laws outside the class and textbook laws) ← `phase17_tables.py` → `paper/sections/fifth-results.tex`; Table 12 (`tab:fifth-verdicts`: the verdicts against the errors, all cells and by whether the condition holds) ← `fifth-verdicts.tex`; Table 13 (`tab:fifth-baselines`: the formula against the four baselines) ← `fifth-baselines.tex`; all three from `phase17/analysis.jsonl`. The headers and the first block headings of the tables are in `fifth.tex`. The table of its laws and the table by law are Tables S34 and S10 of the supplement, below | `phase17.py --part report` → `phase17/summary.md` §1 to §3 and §5 for Tables 11 and 12 (the table sums the cells of §2 into "condition holds" and "condition fails"), §6 for Table 13, §4 for the paragraph "The stricter verdict", §7 and §8 for Section 8.4 (`sec:fifth-sets`). Not in the summary, and computed from `phase17/analysis.jsonl` without a committed script: the paragraph "Where the wrong verdicts are" (the errors of the 46 wrong verdicts, the 21 on one law and the formula selected there, the count without that law, the two intervals for P1), the paragraph "The threshold", the three wrong verdicts on the kink law, the runs in which each estimate is within 0.2 (the column "Baseline within 0.2" of the table is written by `phase17_tables.py`), and the percentiles of the run-by-run differences from the sieves; the numbers of the text are copied into the paper's source by hand | §12.16 |
| Table 14 (rejection of the true form by the statistic of the report, by design, `tab:fifth-size`) and the paragraph "Size" of Section 8.5 (`sec:fifth-size`) | `phase17_tables.py` → `paper/sections/fifth-size.tex`, which sets the first table of `phase17/size.md` (← `phase17_size.py --part report`, from `phase17/size.jsonl`) in LaTeX | §12.16 |
| Section 8.5, the paragraph "Three tuning constants": a summary of the supplement's Section S8.3 (`sec:supp-fifth-sens`) and of its Table S11 (`tab:fifth-sens`), below | `phase17/sensitivity.md`; the numbers are copied into the paper's source by hand | §12.16 |
| Section 8.6 ("What the fifth evaluation changes", `sec:fifth-summary`): 148 of 154 on the twelve laws of the third and fourth evaluations beside 301 of 347 and 72% by law on the thirty-two new ones | `phase17/summary.md` §1; the sum of `phase15/summary.md` §1 and `phase16/summary.md` §1, made after both were read | §12.14, §12.15, §12.16 |
| Section 9.1 (Engel curves: design and a small sample) | `phase6/engel.md`; with the candidates of the method: `phase12/apps.md` §1 | §12.5, §12.11 |
| Table 15 (Engel curves on ENIGH, `tab:enigh-main`) and Section 9.2 | the same sources as Tables S28 and S29 of the supplement: the method's selection on all households and its three verdicts from `phase12/apps.md` §2 (`phase12/apps_enigh.jsonl`); the share of zeros, the verdicts of the pool and the tests of the Working–Leser and quadratic forms from `phase10/enigh.md` (`phase10/enigh.json`). No script writes the table; its rows are assembled from those two files | §12.9, §12.11 |
| Figure 1 (the share of food at home on ENIGH, `fig:enigh-main`) | `phase11_checks.py --part figure` → `paper/figures/enigh_food.pdf` (copy: `phase11/enigh_food.png`); the curve of the method is read from `phase12/apps_enigh.jsonl`; the values of the curves: `phase11/checks.md` §1. The same file is Figure S3 of the supplement | §12.10, §12.11 |
| Section 9.2, the paragraph on the reduced-form check (the deviation of the two food-at-home formulas; the five concordant verdicts kept and the three withheld) | `phase15_enigh.py` → `phase15/enigh_check.md`, from `phase12/apps_enigh.jsonl` and `data/enigh2022.csv`; the numbers are copied into the paper's source (`paper/sections/applications-main.tex`) by hand | §12.14 |
| Section 9.3 ("What the output is used for: functionals of the Engel curve", `sec:apps-use`, in `paper/sections/applications-main.tex`) and Table 16 (the share and the elasticity at median expenditure by sample and weighting, `tab:enigh-use`) | `phase17_tables.py` → `paper/sections/fifth-enigh.tex`, from the tables of `phase17/enigh_use.md` (← `phase17_enigh.py --part report`, from `phase17/enigh_use.json`); the header of the table is in `applications-main.tex`, and the numbers of the text are copied from `enigh_use.md` by hand | §12.16 |
| Section 9.2, the paragraph "A simulation calibrated to the survey" | the sources of Section S11.3 below | §12.10, §12.11 |
| Section 9.4 (orange juice and Angrist–Krueger in brief) | the sources of Sections S11.4 and S11.5 below | §12.5, §12.9, §12.10, §12.11 |

**The supplement**

| In the supplement | Summary file that holds its numbers | README section |
|---|---|---|
| Section S1 (`sec:supp-theory-main`: remarks and discussion for the results of the paper) | no computation of its own. Section S1.6 quotes the distances of the fits of the selected form from `phase13/selfcheck.md` and refers to the sections below for the rest | §12.12 |
| Section S5.1 (`sec:supp-first-scope`: what the design of the first evaluation does not cover) | a list, no computation | |
| Table S1 (the squared-error search with its own pick, `tab:conf-plainsr`) and Section S5.2 (`sec:supp-first-plainsr`) | `phase13_plainsr.py` → `phase13/plainsr.md`, from `phase12/runs.jsonl` and `phase12/arms.jsonl`; the rows are copied into the supplement's source (`paper/sections/supp-first.tex`) by hand | §12.12 |
| Section S5.3 (`sec:supp-first-bylaw`: the positive verdict by law, and the event that the proposition bounds) | by law and with one law left out: `phase13_conditions.py --report` → `phase13/conditions.md` §5; the event of the guarantee: `phase13/fullset.md` §2 | §12.12 |
| Section S5.4 (`sec:supp-first-untrimmed`: the verdict without trimming) | `phase13_untrimmed.py --report` → `phase13/untrimmed.md` §1, §3 and §4 | §12.12 |
| Section S5.5 (`sec:supp-first-fullset`: the verdict over the whole accepted set) and Table S2 (the verdict at other thresholds, `tab:conf-threshold`) | `phase13_fullset.py --report` → `phase13/fullset.md` §1 and §2b (the table), from `phase13/fullset.jsonl`; the rows are copied into the supplement's source by hand | §12.12 |
| Section S5.6 (`sec:supp-first-guards`: the report without the guards of the S statistic) | `phase13/conditions.md` §4 (both guards removed, from `phase13/unguarded.jsonl`); each guard removed alone on twelve runs: `phase13_guards.py` → `phase13/guards.md` | §12.12 |
| Section S5.7 (`sec:supp-first-fstat`: the report and the first-stage F) | counts over the rows of `phase12/arms.jsonl` (the verdict, the first-stage F and the error of each run); they are not in `phase12/summary.md`; `phase12/facts.json`, written by `phase12_tables.py`, has the verdicts by design | §12.11 |
| Section S5.8 (`sec:supp-first-decomp`) and Table S3 (the three outcomes kept apart, `tab:conf-decomp`) | `phase13_decomp.py` → `phase13/decomp.md`, from `phase12/arms.jsonl`; the rows are copied into the supplement's source by hand | §12.12 |
| Section S5.9 (`sec:supp-first-distilled`: what the distilled front adds) | `phase12/summary.md` §2 (recovery on the random laws by law and by design, for the method and the pool) and §4 (coverage) | §12.11 |
| Section S5.10 (`sec:supp-first-poolreport`: the report with the larger candidate set) | `phase13_poolreport.py --report` → `phase13/poolreport.md`; the method's median of 19 candidates: `phase12/summary.md` §8 | §12.12, §12.11 |
| Section S5.11 (`sec:supp-first-laws`) and Table S4 (by law, `tab:conf-laws`) | written by `phase12_tables.py` from `phase12/arms.jsonl`; `phase12/summary.md` §2 ("Fresh runs by law and design", "Held-out laws", "Random laws by law"), §4 (coverage) and §5 (errors by law) hold the same counts by design, which the table pools | §12.11 |
| Section S5.12 (`sec:conf-inference`) and Table S5 (inference on an independent sample, `tab:conf-inference`) | written by `phase12_tables.py` from `phase12/inference.jsonl`; `phase12/inference.md`; the coverage for the law's own form: `phase12/oracle.md` | §12.11 |
| Section S5.13 (`sec:conf-reruns`: repetitions of the search) | `phase13_reruns.py --report` → `phase13/reruns.md`; the earlier measurements it quotes: `phase11/rerun.md` and `phase11/oj.md` §1; the four searches pooled, in its last paragraph: `phase13_union.py --report` → `phase13/union.md` | §12.12, §12.10 |
| Section S6 ("Two bands for the function in the first evaluation", `sec:conf-band`, `paper/sections/supp-bands.tex`) and Table S6 (a sup-t band around the sieve 2SLS curve, `tab:conf-band`). The paper keeps a summary in its Section 5.5 | `phase13_band.py --report` → `phase13/band.md`, from `phase13/band.jsonl`, `band_Jplus2.jsonl` and `band_J10.jsonl`; the rows are copied into the supplement's source by hand | §12.12 |
| Table S7 (a band from the formula confidence set, `tab:conf-formulaband`) and the text on it in Section S6 | `phase13_formulaband.py --report` → `phase13/formulaband.md`, from `phase13/formulaband.jsonl`; the rows are copied into the supplement's source by hand | §12.12 |
| Section S7.1 (`sec:second-secondary`) and Table S8 (the secondary outcomes of the second evaluation, `tab:second-secondary`) | written by `phase14_tables.py` → `paper/sections/second-secondary.tex`, from `phase14/analysis.jsonl`; the same counts are in `phase14/summary.md` | §12.13 |
| Section S7.2 (`sec:supp-second-new`) and Table S9 (the outcomes of the thirty new random laws, `tab:second-new`) | written by `phase14_tables.py` → `paper/sections/second-new.tex`, from `phase14/analysis.jsonl`; the same counts are in `phase14/summary.md` | §12.13 |
| Table S12 (recovery on the main grid, `tab:final-main`) and the text of Section S9.2 | `phase9/summary.md` §1, and the bullet "Median error of the method's pick" in §4; the intervals in Tables S12 to S14: `phase11/arms.md` §2 | §12.8, §12.10 |
| Table S13 (instrument strength, `tab:final-ladder`) | `phase9/summary.md` §2 | §12.8 |
| Table S14 (held-out laws and designs, `tab:final-heldout`) | `phase9/summary.md` §3 | §12.8 |
| Table S15 (the report by the outcome of the run, `tab:ident`) and the paragraphs after it | `phase9/summary.md` §4: the table "The report by the outcome of the run", the bullets after it and the table "False alarms". The comparison without the templates (7%, 18 of 258, seven weak-instrument runs reported as identified) is `phase5/summary.md` §3 | §12.8, §12.4 |
| Table S16 (the formula by the verdict, `tab:final-verdict`) | `phase9/summary.md` §4, first two tables | §12.8 |
| Table S17 (the experiments of Section S10, `tab:experiments`) | a list; run counts as in §3.3 above | |
| Table S18 (plain SR against the one-step search, under both rules, `tab:phase2`) and the text of Section S10.1 | `phase11_rerun_report.py` → `phase11/rerun.md` §1 and §2 (per-cell tables, "Symbolic IV outcomes"); the counts of the first run and the seeds that differ: §4; the sensitivity to K and C, from the first run: `phase2/summary.md` | §12.10, §12.1 |
| Table S19 (baselines, under both rules, `tab:phase3`) and the text of Section S10.2 | `phase11_rerun_report.py` → `phase11/rerun.md` §1 and §3 ("Headline" and per-cell tables); the paired counts between generators and between rules, and the median time of a distilled search, are in §5 of that file; the first run: `phase3/summary.md` | §12.10, §12.2 |
| Table S20 (the four fronts pooled, `tab:breadth`), Table S21 (rules by candidate sets, `tab:rules`) | `phase4/summary.md` §1, §2 and §3 | §12.3 |
| Figure S1 (recovery against sample size, `fig:nscale`), Figure S2 (separation margin, `fig:separation`) | `phase4_report.py` → `phase4/fig_nscale_light.png`, `phase4/fig_separation_light.png`; `phase4/summary.md` §4 and §7 | §12.3 |
| Table S22 (five selection statistics, `tab:statistic`) and the measured event, Section S10.4 | `phase8/summary.md`, `phase8/hetero.md`, `phase8/sandwich.md` | §12.7 |
| Table S23 (demand and labour-supply shapes, `tab:environments`), Section S10.5 | `phase6/summary.md` | §12.5 |
| Table S24 (search budget and templates, `tab:budget`), Section S10.6 | `phase7/budget.md` | §12.6 |
| Table S25 (inference after selection, `tab:inference`), Section S10.7 | `phase5/summary.md` §1 | §12.4 |
| Section S10.8 and Table S35 (selection on a separate sample, `tab:split`) | `phase5/summary.md` §2 | §12.4 |
| Section S10.9 (a four-point instrument) | `phase5/discrete.md` | THEORY §5 |
| Section S10.10 and Table S26 (candidate sets under the final rule, `tab:arms`) | `phase11/arms.md` §1; the fourth comparison (a menu with a specification test): §3 | §12.10 |
| Table S27 (Engel curves, FES, with the pooled candidates, `tab:engel`), Section S11.1 | `phase6/engel.md`, `engel_synthetic.md` | §12.5 |
| Section S11.1, the paragraph on the candidates of the method | `phase12/apps.md` §1 | §12.11 |
| Table S28 (Engel curves, ENIGH, with the pooled candidates, `tab:enigh`) | `phase10/enigh.md` | §12.9 |
| Table S29 (Engel curves, ENIGH, with the candidates of the method, `tab:enigh-method`) and the method's food-at-home formula in Section S11.2 | `phase12/apps.md` §2: the table of the 24 runs (selection, source, verdict and distance, of which the supplement prints the full-sample formula and the three verdicts and distances per share) and "Food at home, all households: the new selection in full" | §12.11 |
| Figure S3 (the share of food at home on ENIGH, `fig:enigh`) and the paragraph on it | the file of the paper's Figure 1: `phase11_checks.py --part figure` → `paper/figures/enigh_food.pdf`; the values of the curves: `phase11/checks.md` §1 | §12.10, §12.11 |
| Section S11.2, the hold-out paragraph | `phase10/enigh_holdout.md` (the selections and the uncorrected statistics), `phase11/checks.md` §3 (the corrected ones); which first-half selections are also the method's: `phase12/apps.md` §2, "Hold-out check" | §12.9, §12.10, §12.11 |
| Section S11.2, the paragraph on the critical value, the optimizer and the penalty | `phase11/checks.md` §2, §5 and §4 | §12.10 |
| Table S30 (food at home across instrument sets and household sizes, `tab:enigh-bases`) | `phase12/enigh_bases.md` | §12.11 |
| Section S11.3 and Table S31 (the simulation calibrated to the survey, `tab:enigh-sim`) | `phase11/calibrated.md`; with the candidates of the method: `phase12/apps.md` §5 | §12.10, §12.11 |
| Section S11.4 (orange juice) | `phase10/summary.md`; the sentence on χ²(K − p): `phase11/checks.md` §2; the sentences on the second run and on the logarithm of the number of weeks: `phase11/oj.md` §1 and §2; the sentence on the candidates of the method: `phase12/apps.md` §3 | §12.9, §12.10, §12.11 |
| Section S11.5 (Angrist–Krueger) | `phase6/ak.md`; the second run, with the candidates of the method: `phase12/ak_method.md` (and `phase12/apps.md` §4 for what the saved selection alone determines) | §12.5, §12.11 |
| Table S32 (the thirty new random laws of the second evaluation, `tab:second-newlaws`), the first table of Section S12 ("Additional tables", `app:tables`) | written by `phase14_tables.py` → `paper/sections/second-newlaws.tex`, from `phase14/laws.json` | §12.13 |
| Table S33 (the twelve laws outside the class of the third evaluation, `tab:third-laws`). The fourth evaluation uses the same laws and has no table of laws | written by `phase15_tables.py` → `paper/sections/third-laws.tex`, from `phase15/laws.json` | §12.14 |
| Table S34 (the thirty-two laws outside the class of the fifth evaluation, `tab:fifth-laws`) | written by `phase17_tables.py` → `paper/sections/fifth-laws.tex`, from `phase17/laws.json` | §12.16 |
| Section S8 ("Further results of the fifth evaluation", `sec:supp-fifth`, `paper/sections/supp-fifth.tex`): Table S10 (`tab:fifth-bylaw`: each of the thirty-two laws in its 35 runs, with the median errors of the formula, of the two sieves and of the control-function regression) in Section S8.1 (`sec:supp-fifth-bylaw`); the candidate sets and the second search in Section S8.2 (`sec:supp-fifth-sets`); Table S11 (`tab:fifth-sens`: one tuning constant changed at a time) in Section S8.3 (`sec:supp-fifth-sens`) | `phase17_tables.py` → `paper/sections/fifth-bylaw.tex`, from `phase17/analysis.jsonl` (the counts by law are those of `phase17/summary.md` §3; the medians by law are computed by the script), and → `paper/sections/fifth-sens.tex`, which sets the table of `phase17/sensitivity.md` in LaTeX; the text of Section S8.2 from `phase17/summary.md` §7 and §8; the selected formula on `p17_bump_7` (a multiple of log x in 17 of its 21 amended runs) is read from `analysis.jsonl` without a committed script | §12.16 |
| Table S36 (two values of τ, `tab:tau`) | `phase5/summary.md` §3 | §12.4 |
| Table S37 (compute, `tab:compute`) and the paragraph after it | §3.3 above; the table has rows up to Phase 12; the paragraph after it gives the times of Phases 13 to 17, which §3.3 has by step | |

The numbers are those of `paper/main.aux` and `paper/supplement.aux` after the build of 69 and 73 pages (the
`\newlabel` lines of the two files give the printed number of every label). `phase11/arms.md` calls the
supplement's Section S9 "Section 5" in a heading, as it was numbered when the file was written, and
`phase12_tables.py` and the files of Phase 12 say "confirmatory evaluation" for what the paper's Section 5 titles
"Evaluation".

### 6.2 Numbering of the results

The paper and the supplement number their results in order of appearance, one counter per kind and per document,
with an S before the numbers of the supplement. THEORY.md, the Lean files under `lean/` and the comments in the
code keep the earlier names, in which a result is numbered after the theorem it belongs to. In the source each
statement carries the label `res:<earlier name>`, so the correspondence below is read from `paper/main.aux` and
`paper/supplement.aux` after a build. Four results of the paper were added after THEORY.md and the formalization
and have a label in the same style but no entry in THEORY.md: `res:Proposition1.3`, `res:Lemma5`,
`res:PropositionNS` and `res:PropositionND`.

| THEORY.md and Lean (label in the source) | Printed number | Document | Lean |
|---|---|---|---|
| Lemma 1 | Lemma 1 | paper | `Lemma1.lean` |
| Lemma 2 | Lemma 2 | paper | not formalized: its proof applies cited theorems |
| Theorem 1 (i), (ii) | Theorem 1 | paper | `Thm1.lean` |
| Corollary 1.1 | Corollary 1 | paper | not formalized: its proof applies cited theorems |
| Proposition 1.3 (the pilot-weight statistic; new) | Proposition 1 | paper | its deterministic steps are in `PilotWeight.lean`; the probabilistic ones are not formalized |
| Theorem 1 (iii) | Theorem S1 | supplement | `Thm1iiiSelected.lean` |
| Proposition NS (formulas with a switch; label `res:PropositionNS`, no entry in THEORY.md) | Proposition S1 | supplement | no file in `lean/SymbolicIV/`; not machine-checked |
| Proposition 5 | Proposition 2 | paper | `Prop33Prop5.lean` (the event logic and part (c)) |
| Proposition ND (near-duplicates; label `res:PropositionND`, no entry in THEORY.md) | Proposition 3 | paper | no file in `lean/SymbolicIV/`; not machine-checked |
| Lemma 5 (trimmed distances; new) | Lemma 3 | paper | added after the formalization; not machine-checked |
| Proposition 1.2 | Proposition S2 | supplement | added after the formalization; not machine-checked |
| Proposition 4 | Proposition S3 | supplement | `Prop4.lean` |
| Theorem 3(a), Theorem 3(b) | Theorem S2, Theorem S3 | supplement | `Thm3a.lean`, `Thm3b.lean` |
| Lemma 4 | Lemma S1 | supplement | `Lemma4a.lean` for part (a); part (b) not formalized: its proof applies cited theorems |
| Proposition 3.3 | Proposition S4 | supplement | `Prop33Prop5.lean` |
| Proposition 2.1 | Proposition S5 | supplement | `Prop21.lean` |
| Theorem 2 | Theorem S4 | supplement | `Thm2Assembly.lean`, `Thm2Conditioning.lean`, `TreeCount.lean` |
| Corollary 2.2, Corollary 2.3 | Corollary S1, Corollary S2 | supplement | `Cor22.lean` (the algebra of Corollary 2.2) |
| Proposition 2.4 | Proposition S6 | supplement | `Prop24.lean` |
| Corollary 2.5 | Corollary S3 | supplement | `Lemma3Algebra.lean` (the sandwich) |
| Lemma 3 (concentration) | Lemma S2 | supplement | `Lemma3Algebra.lean`, `Thm2Conditioning.lean` |
| Conjecture 4(c) | Conjecture S1 | supplement | a conjecture; not proved |
| Assumption (A5) | Assumption (A4) | paper | |

The last column names the file of `lean/SymbolicIV/` by its file name; `lean/REPORT.md` and
`lean/FORMALIZATION_PLAN.md` say what each file proves and are the reference for it. In the paper, Lemma 3 is now
the lemma on trimmed distances; the concentration lemma that earlier versions printed as Lemma A.1 is Lemma S2 of
the supplement. The proofs of the paper's results are in its Appendix A, those of the supplement's in its Section S4,
except Theorem S1 and Proposition S1, which are proved where they are stated (Sections S1.4 and S1.5).

---

## 7. Inventory of the committed results

Record counts are lines of the JSONL files. `replication/checksums.sha256` has the SHA-256 of each of the 153 files
that `replication/clear_results.py` lists; `sha256sum -c replication/checksums.sha256` (or `Get-FileHash` on
Windows) checks a copy of the repository. The file is regenerated, after any result changes, from the repository
root by

```
python replication/clear_results.py | grep '^experiments' | tr '\\' '/' | tr -d '\r' | LC_ALL=C sort | xargs sha256sum -b > replication/checksums.sha256
```

(Git Bash on Windows, or any POSIX shell). `clear_results.py` lists every `*.jsonl`, `*.json`, `*.md` and `*.png`
file directly under a folder `experiments/phase*`, so the command covers the files of a new phase without change;
the count of 153 is that of Phases 2 to 17 (129 for Phases 2 to 14, the 9 files of Phase 15, the 4 of Phase 16 and the 11 of Phase 17). The hashes are of the files as they are on the machine that produced
them, where the text files have Windows line endings; §8 says what that means for a checkout elsewhere.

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
| `phase11/enigh_food.png`, `enigh_food_subsamples.png` | | copies of the paper's figure `paper/figures/enigh_food.pdf` and of the same for the two subsamples; the first was drawn again after `phase12_apps.py`, with the selection of the method |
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
| `phase12/facts.json` | | the counts that the text of the paper's Section 5 quotes and `summary.md` does not print; written by `phase12_tables.py` |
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

**The names of the verdicts in the records.** The run records of Phases 12 to 17 (`diagnostic.verdict` in
`phase12/arms.jsonl`, `phase14/arms.jsonl`, `phase15/arms.jsonl`, `phase16/arms.jsonl` and `phase17/arms.jsonl`; `verdict`, `verdict_trimmed`, `verdict_untrimmed`, `verdict_method`,
`verdict_fullset` and `verdict_guarded` in the files of Phase 13; `verdict` in `phase14/analysis.jsonl`, in
`phase15/analysis.jsonl` and `exploration.jsonl`, in `phase15/enigh_check.json`, in `phase16/analysis.jsonl` and in `phase17/analysis.jsonl`,
`sensitivity.jsonl` and `enigh_use.json`)
name the verdicts of the report as the code does: `identified`, `weakly identified` and `rejected`. The paper, README
§12.11 to §12.16 and the summaries written by the report scripts call them concordant, discordant and rejected, in
that order: `identified` is concordant and `weakly identified` is discordant.

Not in the package: `data/` (§2), `experiments/phase4/logs/`, `experiments/phase8/logs/`, `experiments/phase9/logs/`, `experiments/phase10/logs/`, `experiments/phase11/logs/` and `logs/` at the repository root (job logs; the timings of §3.3 come from them),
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
- **Row order.** Analysis files written by several workers list rows in completion order; compare them sorted (§5.5).
- **Checksums fail on a checkout with LF line endings.** `replication/checksums.sha256` hashes the result files as
  they are on the original Windows machine, where git's line-ending conversion gives the text files (`*.jsonl`,
  `*.json`, `*.md`) CRLF endings. On a checkout that keeps LF endings (the default on Linux and macOS) the text
  files hash differently although their content is the same; the four PNG figures are unaffected. To check such a
  copy, compare after converting (`unix2dos`, or `sed 's/$/\r/'`), or compare the content with `git diff`.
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
- **Timestamps** in the logs and in this guide are local time (UTC+1).

---

## 9. Licence, citation and contact

The code, scripts and run records are the work of Manuel Sanchez and are released under the MIT licence
(`LICENSE`); the working paper in `paper/` is under CC BY 4.0 (`paper/LICENSE.md`); the third-party data are not
redistributed and remain under their sources' terms (§2). Cite the paper and this repository's commit hash
(`git rev-parse HEAD`), or the Zenodo DOI of the release, when reporting a replication; `CITATION.cff` has the
citation. For double-blind review, remove this section from the submitted copy.

## 10. Machine-checked proofs (Lean 4)

The deterministic content of the theory (THEORY.md; Appendix A of the paper and Section S4 of the supplement) is formalized in Lean 4 with Mathlib under `lean/`: one file per result, except Lemma 2, Corollary 1.1 and Lemma 4(b), whose proofs apply cited theorems, and Proposition 1.2, Lemma 5, Proposition NS and Proposition ND, which were added after the formalization and are not machine-checked; the deterministic steps of Proposition 1.3 are in the file `PilotWeight.lean` (the names are those of THEORY.md and of the labels in the paper's source, see §6.2). The files are in `lean/SymbolicIV/`, the specification of what each file proves in `lean/FORMALIZATION_PLAN.md`, and the outcome in `lean/REPORT.md`. The probabilistic tools that Mathlib does not provide (the matrix Bernstein inequality, the Hsu–Kakade–Zhang quadratic-form inequality, McDiarmid's inequality, the central limit theorem and Slutsky's lemma) enter as named hypotheses; everything from those tools onward is checked by the kernel.

To re-check: install elan (https://github.com/leanprover/elan), then from `lean/` run `lake exe cache get` (downloads the prebuilt Mathlib, about 7 GB, into the git-ignored `lean/.lake/`) and `lake build`. The toolchain is pinned by `lean/lean-toolchain` (Lean 4.35.0) and `lean/lake-manifest.json` (Mathlib v4.35.0). A successful build ends with `Build completed successfully`; every `#print axioms` line in the output must list only `propext`, `Classical.choice` and `Quot.sound`. On the author's laptop the full build takes about two minutes after the cache download.
