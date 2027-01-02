#!/usr/bin/env bash
# Reruns every experiment stage behind README section 12, in order (REPLICATION.md, section 5.4). Linux, macOS, Git Bash.
# Phases 2 to 11 are the experiments on which the method was developed; Phase 12 is the confirmatory evaluation;
# Phase 13 analyses the runs of Phase 12 further and repeats the searches of 152 of them; Phase 14 is the
# second evaluation specified in advance (laws outside the formula class, 708 new searches); Phase 15 is the
# third (the report with a reduced-form check, 512 new searches); Phase 16 is the fourth (the amended report at
# a larger sample and with an intermediate instrument, 384 new searches); Phase 17 is the fifth (the amended
# report on thirty-two new laws with four baselines, 1,420 new searches), with the size of the report's test, the
# sensitivity to three tuning constants and the functionals of the food-at-home Engel curve on ENIGH 2022.
# Phase 18 is the sixth evaluation (three searches pooled with the templates against the simpler candidate sets,
# 2,560 new searches on 512 samples), with the scoring of its fifteen expectations; Phase 19 audits the report
# numerically on 216 runs of Phase 17 and studies the size and power of three statistics; Phase 20 is the
# robustness of the applications (six new searches on ENIGH 2022); Phase 21 analyses the records of the five
# earlier evaluations again; Phase 22 recomputes the reduced-form check with a stable version; Phase 24
# repeats the sixth evaluation on samples that share no draws (3,456 new searches on 1,152 samples), with the
# scoring of its six expectations; Phase 26 is the evaluation over the number of regressors and the sample size
# (7,776 new searches on 1,944 samples), with the scoring of its eight expectations; Phase 27 the evaluation over
# the strength of the instruments at two regressors (1,296 new searches on 432 samples), with the scoring of its
# six expectations and the record's tables of both; Phase 28 the Engel curves with two regressors on
# ENIGH 2022 (72 new searches), with the record's tables and figure; Phase 29 the records of every candidate of
# Phases 26 and 27 with its error and the exploration of selection rules on them (no search; not specified in
# advance); Phase 30 the test on new samples of the selection rule and the verdict that use the distance from
# the first step (2,376 new searches on 792 samples), with the scoring of its seven expectations; Phase 31
# the test of the same rule on new samples of the heteroskedastic cell, where the control-function condition
# fails (648 new searches on 216 samples), with the scoring of its five expectations; Phase 32 the same
# rule applied after the fact to the saved candidates of Phase 28 (no search; not specified in advance); Phase 33
# an exploration on used samples of which estimate to report where the verdict of that rule is not positive (no
# search; not specified in advance; not evidence); Phase 34 the test on new samples of what it led to, the
# control-function regression extended with products of first-stage residuals and instruments and reported behind
# a test of the control-function condition (3,240 first-step samples without search and 1,944 new searches on 648
# samples), with the scoring of its thirteen expectations; Phase 35 that extended first step applied
# after the fact, in an adapted form, to the Engel curves of Phase 28, with a calibration of its test on the
# design of the application (no search; not specified in advance; not a test); Phase 36 explorations on
# used samples of rules that try the listed forms first, of the strength of the instruments in conventional
# units and of intervals after the selection, and the one procedure built on the control function on used samples
# and, post hoc, on the Engel curves of Phase 28 (no search; not specified in advance; not evidence); Phase 37,
# the evaluation of that procedure on 54 new laws and six designs (2,916 new searches on 972 samples), with
# the scoring of its ten expectations, the tables and figures of the paper, an analysis after the fact, the results by
# the signal-to-noise ratio of the law (post hoc), a check of the control-function condition at n = 32,000
# (development, post hoc; no search) and, where the development records are present, the tables of the development.
# Phase 38, a second evaluation specified before any of its samples was drawn: the procedure with a check of its
# condition on 72 new laws and seven designs (792 samples, with their searches), with the scoring of its fourteen
# expectations and the tables of the paper; and Phase 39, last, the procedure with the check on three public
# samples of household budgets,
# specified before any model was fitted on them (36 units, with their searches), which runs only where its data
# files are in data/candidates (REPLICATION.md, section 2).
# Phase 23
# (an exploratory diagnosis) and Phase 25 (development trials on trial seeds) are not steps.
# Phases 2 to 17 run in the order of their numbers; the steps of Phases 18 to 22 are in the order of what each reads,
# and those of Phases 24 and 26 to 39 come last. The steps of Phases 18 to 22, 24 and 26 to 39 were added after those
# phases were specified (after they were written, for Phases 32, 33, 35 and 36), and the chain was not executed with them.
# Every script skips the runs already in its output file, so the chain is resumable: after an interruption, run it again.
# To start from scratch, first run:   python replication/clear_results.py --yes      (or --move-to DIR)
# From a terminal:                     bash replication/run_all.sh
# Detached:                            nohup bash replication/run_all.sh > /dev/null 2>&1 &
# Progress: experiments/phase4/logs/run_all.out.log; each step writes experiments/phase4/logs/<step>.out.log and .err.log.
# About 62 hours on a 4-core laptop for Phases 2 to 10, one process per step, up to about 95 more for Phase 11,
# about 28 more for Phase 12 and about 11 more for Phase 13, then about 7 for Phase 14, about 4 for Phase 15, about 4 for Phase 16, about 34 for Phase 17,
# about 30 for Phase 18 with 3 workers, about 32 worker-hours for Phase 19, about 12 for Phase 20, about 6 for Phase 21
# under one for Phase 22, about 37 for Phase 24 with 2 workers, about 1.2 for the laws of Phase 26 and then
# about 75 for its run and analysis (74.4 h for the run, of which the first 22.2 with 3 workers and the other 52.2
# with 4, and 41 minutes for the analysis), about 11.3 for Phase 27 with 4 workers (11.2 h and 8 minutes),
# about 14.5 for Phase 28 with 1 worker, about 1.7 for Phase 29 with 3 workers, about 21.8 for Phase 30 with
# 3 workers, about 8.7 for Phase 31 with 3 workers, 95 seconds for Phase 32, about 1.0 for Phase 33 with 2 workers,
# about 25.2 for Phase 34 with 3 workers, about 25 minutes for Phase 35 with 2 workers, 7,450 seconds with 2
# workers and 1,402 with one for the two long steps of its explorations and 5.8 and 4.2 worker-hours for the two
# long steps of its procedure built on the control function for Phase 36, and about 30.7 hours with 3 workers
# for Phase 37 (80.9 worker-hours summed over its run records; REPLICATION.md, section 3.3), about 47.7 hours of
# wall time with 3 workers for Phase 38 (about 12.3 of them with the laptop in hibernation or standby; 126.5
# worker-hours summed over its records) and 66 minutes with 3 workers for Phase 39.
# Phases 3 and 4 can
# instead be run as two shards side by side
# (REPLICATION.md, section 5.4); the later steps then continue from here.
set -u
cd "$(dirname "$0")/.."
PY=.venv/bin/python
[ -x "$PY" ] || PY=.venv/Scripts/python.exe
LOGS=experiments/phase4/logs
mkdir -p "$LOGS"

log() { echo "$(date '+%F %T') $*" >> "$LOGS/run_all.out.log"; }
step() {  # step <name> <script and arguments>: appends stdout and stderr to the step's logs; records a failure and goes on
    local name=$1; shift
    if ! "$PY" -u "$@" >> "$LOGS/$name.out.log" 2>> "$LOGS/$name.err.log"; then
        log "FAILED: $name (see $LOGS/$name.err.log); the chain continues, rerun this script to resume"
    fi
}

log "run_all started"
step fetch                 experiments/fetch_data.py
log "data fetched"

step phase2                experiments/phase2.py --part main
step phase2                experiments/phase2.py --part sensitivity
step phase2-report         experiments/phase2_report.py
log "phase 2 done"

step phase3                experiments/phase3.py
step phase3-report         experiments/phase3_report.py
log "phase 3 done"

step phase4-search         experiments/phase4.py --grid breadth nscale nomax cf
step phase4-headline       experiments/phase4.py --grid headline
step phase4-analysis       experiments/phase4_analysis.py --workers 8
step phase4-separation     experiments/phase4_analysis.py --separation --workers 8
step phase4-report         experiments/phase4_report.py
log "phase 4 done"

step phase5-inference      experiments/phase5_inference.py --workers 8
step phase5-split          experiments/phase5_split.py --workers 8
step phase5-identification experiments/phase5_identification.py --workers 8
step phase5-discrete       experiments/phase5_discrete.py
step phase5-report         experiments/phase5_report.py
log "phase 5 done"

step phase6-search         experiments/phase6_simulated.py --part search
step phase6-analyze        experiments/phase6_simulated.py --part analyze --workers 8
step phase6-report         experiments/phase6_simulated.py --part report
step phase6-ak             experiments/phase6_ak.py
step phase6-engel          experiments/phase6_engel.py --data data/engel95.csv
step phase6-engel-synthetic experiments/phase6_engel.py --synthetic
log "phase 6 done"

step phase7-search         experiments/phase7_budget.py --part search
step phase7-analysis       experiments/phase7_budget.py --part analyze --workers 8
step phase7-report         experiments/phase7_budget.py --part report
log "phase 7 done"

step phase8-commonscale   experiments/phase8_commonscale.py --workers 8
step phase8-commonscale-report experiments/phase8_commonscale.py --report
step phase8-hetero-search experiments/phase8_hetero.py --part search
step phase8-hetero-analysis experiments/phase8_hetero.py --part analyze --workers 8
step phase8-hetero-report experiments/phase8_hetero.py --part report
step phase8-sandwich      experiments/phase8_sandwich.py
log "phase 8 done"

step phase9-search        experiments/phase9.py --part search
step phase9-analysis      experiments/phase9.py --part analyze --workers 8
step phase9-report        experiments/phase9.py --part report
log "phase 9 done"

step phase10-enigh        experiments/phase10_enigh.py
step phase10-enigh-holdout experiments/phase10_enigh.py --holdout
step phase10-oj           experiments/phase10_oj.py --part run --specs promo cross
step phase10-oj-independence experiments/phase10_oj.py --part independence
step phase10-oj-report    experiments/phase10_oj.py --part report
log "phase 10 done"

step phase11-checks       experiments/phase11_checks.py --part figure critical holdout bic bic_verdicts bic_ar optimizer optimizer_set
step phase11-checks       experiments/phase11_checks.py --part optimizer_set --runs 64
step phase11-checks       experiments/phase11_checks.py --part optimizer_set --runs 16
step phase11-checks-report experiments/phase11_checks.py --part report
step phase11-arms         experiments/phase11_arms.py --part compute --workers 3
step phase11-arms-report  experiments/phase11_arms.py --part report
step phase11-calibrated-A experiments/phase11_calibrated.py --part A
step phase11-calibrated-B experiments/phase11_calibrated.py --part B
step phase11-calibrated-report experiments/phase11_calibrated.py --report
step phase11-rerun        experiments/phase11_rerun.py --part p2 p3
step phase11-rerun-report experiments/phase11_rerun_report.py
step phase11-oj           experiments/phase11_oj.py --part run
step phase11-oj-report    experiments/phase11_oj.py --part report
log "phase 11 done"

step phase12-laws         experiments/phase12.py --part laws
step phase12-search       experiments/phase12.py --part search
step phase12-compute      experiments/phase12.py --part compute --workers 3
step phase12-report       experiments/phase12.py --part report
step phase12-inference    experiments/phase12_inference.py --workers 3
step phase12-inference-report experiments/phase12_inference.py --report
step phase12-oracle       experiments/phase12_oracle.py
step phase12-enigh        experiments/phase12_enigh.py
step phase12-apps         experiments/phase12_apps.py --part run --workers 5
step phase12-apps-report  experiments/phase12_apps.py --part report
step phase12-ak           experiments/phase12_ak.py
step phase12-figure       experiments/phase11_checks.py --part figure
step phase12-tables       experiments/phase12_tables.py
log "phase 12 done"

step phase13-decomp       experiments/phase13_decomp.py
step phase13-band         experiments/phase13_band.py --workers 3
step phase13-band-Jplus2  experiments/phase13_band.py --variant Jplus2 --workers 2
step phase13-band-J10     experiments/phase13_band.py --variant J10 --workers 2
step phase13-band-report  experiments/phase13_band.py --report
step phase13-untrimmed    experiments/phase13_untrimmed.py --workers 2
step phase13-untrimmed-report experiments/phase13_untrimmed.py --report
step phase13-selfcheck    experiments/phase13_selfcheck.py --workers 2
step phase13-selfcheck-report experiments/phase13_selfcheck.py --report
step phase13-poolreport   experiments/phase13_poolreport.py --workers 2
step phase13-poolreport-report experiments/phase13_poolreport.py --report
step phase13-plainsr      experiments/phase13_plainsr.py
step phase13-formulaband  experiments/phase13_formulaband.py --workers 2
step phase13-formulaband-report experiments/phase13_formulaband.py --report
step phase13-weight       experiments/phase13_weight.py
step phase13-reruns       experiments/phase13_reruns.py --workers 2
step phase13-reruns-report experiments/phase13_reruns.py --report
step phase13-fullset      experiments/phase13_fullset.py --workers 2
step phase13-fullset-report experiments/phase13_fullset.py --report
step phase13-conditions   experiments/phase13_conditions.py --part conditions --workers 2
step phase13-unguarded    experiments/phase13_conditions.py --part unguarded --workers 2
step phase13-conditions-report experiments/phase13_conditions.py --report
step phase13-guards       experiments/phase13_guards.py
step phase13-union        experiments/phase13_union.py --workers 2
step phase13-union-report experiments/phase13_union.py --report
log "phase 13 done"

# phase14-laws draws the laws of the second evaluation again into experiments/phase14/laws.json. The draw is seeded
# (20261207 and 20261208), so it gives the committed file; it takes tens of minutes. If laws.json is in place (it was
# not cleared, or the chain is resumed) the step stops with "the laws are drawn once", which is recorded as a failure
# of the step, and the chain goes on with the file as it is.
step phase14-laws         experiments/phase14.py --part laws
step phase14-run          experiments/phase14.py --part run --workers 3
step phase14-analyse      experiments/phase14.py --part analyse --workers 3
step phase14-report       experiments/phase14.py --part report
step phase14-tables       experiments/phase14_tables.py
log "phase 14 done"

# phase15-laws writes the laws of the third evaluation again into experiments/phase15/laws.json. The draw is seeded
# (20261215), so it gives the committed file; it takes seconds. If laws.json is in place (it was not cleared, or the
# chain is resumed) the step stops with "the laws are written once", which is recorded as a failure of the step, and
# the chain goes on with the file as it is. phase15-exploration reads the records of Phases 12 and 14
# (phase12/arms.jsonl, phase14/arms.jsonl) and phase15-enigh reads phase12/apps_enigh.jsonl and data/enigh2022.csv,
# so both come after those phases; neither runs a search.
step phase15-laws         experiments/phase15.py --part laws
step phase15-run          experiments/phase15.py --part run --workers 3
step phase15-analyse      experiments/phase15.py --part analyse --workers 3
step phase15-report       experiments/phase15.py --part report
step phase15-tables       experiments/phase15_tables.py
step phase15-exploration  experiments/phase15_exploration.py --workers 3
step phase15-enigh        experiments/phase15_enigh.py
log "phase 15 done"

# Phase 16 draws no laws: it reads experiments/phase15/laws.json, so it comes after phase15-laws. phase16-run makes
# 384 new searches and scores them; phase16-analyse and phase16-report run no search. phase16-tables writes
# paper/sections/fourth-results.tex.
step phase16-run          experiments/phase16.py --part run --workers 3
step phase16-analyse      experiments/phase16.py --part analyse --workers 3
step phase16-report       experiments/phase16.py --part report
step phase16-tables       experiments/phase16_tables.py
log "phase 16 done"

# phase17-laws draws the thirty-two laws of the fifth evaluation again into experiments/phase17/laws.json. The draw is
# seeded (20261220) and has no screening, so it gives the committed file; it takes seconds. If laws.json is in place
# (it was not cleared, or the chain is resumed) the step stops with "the laws are drawn once", which is recorded as a
# failure of the step, and the chain goes on with the file as it is. phase17-run makes 1,420 new searches (1,740 with
# the distilled fronts of two cells) and scores them; phase17-analyse computes the check, the four baselines and the
# other candidate sets and runs no search (it is slow at n = 8,000, where kernel IV takes minutes per run).
# The size study (phase17-size-*) simulates its own samples and reads no record. The sensitivity study
# (phase17-sens-*) reads the fronts of phase17/runs.jsonl, so it comes after phase17-run. phase17-enigh-search makes
# three searches on data/enigh2022.csv; phase17-enigh-analyse also reads phase10/enigh.json and
# phase12/apps_enigh.jsonl, so it comes after those phases. phase17-tables writes paper/sections/fifth-*.tex from the
# files of all four and comes last.
step phase17-laws           experiments/phase17.py --part laws
step phase17-run            experiments/phase17.py --part run --workers 3
step phase17-analyse        experiments/phase17.py --part analyse --workers 3
step phase17-report         experiments/phase17.py --part report
step phase17-size-run       experiments/phase17_size.py --part run --workers 1
step phase17-size-report    experiments/phase17_size.py --part report
step phase17-sens-run       experiments/phase17_sensitivity.py --part run --workers 3
step phase17-sens-report    experiments/phase17_sensitivity.py --part report
step phase17-enigh-search   experiments/phase17_enigh.py --part search
step phase17-enigh-analyse  experiments/phase17_enigh.py --part analyse
step phase17-enigh-report   experiments/phase17_enigh.py --part report
step phase17-tables         experiments/phase17_tables.py
log "phase 17 done"

# phase18-laws draws the twenty-eight laws of the sixth evaluation again into experiments/phase18/laws.json (the
# four textbook laws are not drawn). The draw is seeded (20261222, 20261223) and is expected to give the committed
# file; the script's docstring gives 73 minutes with 3 workers. It reads the laws of Phases 12, 14 and 17, so it comes
# after their laws steps. If laws.json is in place the step stops with "the laws are drawn once", which is recorded as
# a failure of the step, and the chain goes on with the file as it is. phase18-run makes 2,560 new searches on 512
# samples and scores 5,056 candidate sets (28.0 h with 3 workers as measured); phase18-analyse computes the six
# baselines, the errors and the whole-set verdicts and runs no search. phase18-stable recomputes the reduced-form
# check with the stable version; phase18-expectations scores the fifteen expectations from summary.md, the records
# and stable_check.jsonl, and reads the git history, so it comes after phase18-report and phase18-stable.
# phase18-byseed also reads arms.jsonl of Phases 12 and 14 to 17.
step phase18-laws          experiments/phase18.py --part laws
step phase18-run           experiments/phase18.py --part run --workers 3
step phase18-analyse       experiments/phase18.py --part analyse --workers 3
step phase18-report        experiments/phase18.py --part report
step phase18-stable        experiments/phase18_expectations.py --part stable
step phase18-expectations  experiments/phase18_expectations.py --part report
step phase18-byseed        experiments/phase18_byseed.py
log "phase 18 done"

# Phase 19, the numerical audits, runs no search. phase19-stat-sets, phase19-fullset-run and phase19-audit-run
# read 216 runs of Phase 17 (phase17/arms.jsonl, analysis.jsonl), so they come after phase17-analyse;
# phase19-stat-size simulates 4,800 samples of its own and reads no record. About 32 worker-hours in all as measured
# (2.0, 10.6, 3.6 and 15.9); the number of workers of the original runs was not recorded, 3 is the scripts' default.
step phase19-stat-sets       experiments/phase19_stat.py --part sets --workers 3
step phase19-stat-size       experiments/phase19_stat.py --part size --workers 3
step phase19-stat-report     experiments/phase19_stat.py --part report
step phase19-fullset-run     experiments/phase19_fullset.py --part run --workers 3
step phase19-fullset-report  experiments/phase19_fullset.py --part report
step phase19-audit-run       experiments/phase19_audit.py --part run --workers 3
step phase19-audit-report    experiments/phase19_audit.py --part report
log "phase 19 done"

# Phase 20, the robustness of the applications. The ENIGH steps read data/enigh2022.csv and the fronts of
# phase17/enigh_use.json, so they come after phase17-enigh-analyse; phase20-rank-run reads data/ak91.dta and records
# of Phases 4, 5 and 12; phase20-oj-run reads the orange-juice file and records of Phases 11 and 12.
# phase20-weighted-search makes one weighted search and phase20-stability-search five unseeded ones; a search whose
# front is saved is not made again. The two --only arguments give the units of the committed records: without them
# phase20-weighted-run bootstraps all four cells and phase20-exclusion-quad computes all 17 units.
# phase20-uncertainty-run reads the pooled set of stability.jsonl. phase20-domain-run reads the records of the
# weighted, stability, exclusion and orange-juice steps, so it comes after them, and the report of phase20_oj.py
# reads domain.jsonl, so the reports come after it. phase20-figure reads stability.jsonl and weighted.jsonl and writes
# paper/figures/enigh_food_forms.pdf. About 12 hours summed over the units as measured; the number of workers of the
# original runs was not recorded, 2 is the example of the scripts' docstrings.
step phase20-weighted-search     experiments/phase20_weighted.py --part search
step phase20-weighted-run        experiments/phase20_weighted.py --part run --workers 2 --only analyse boot:UW
step phase20-stability-search    experiments/phase20_stability.py --part search
step phase20-stability-run       experiments/phase20_stability.py --part run --workers 2
step phase20-exclusion-run       experiments/phase20_exclusion.py --part run --workers 2
step phase20-exclusion-quad      experiments/phase20_exclusion.py --part quad --only lin:-1 lin:-2 sq:+1 sq:+2
step phase20-uncertainty-run     experiments/phase20_uncertainty.py --part run --workers 2
step phase20-rank-run            experiments/phase20_rank.py --part run --workers 2
step phase20-oj-run              experiments/phase20_oj.py --part run --workers 2
step phase20-oj-audit            experiments/phase20_oj.py --part audit
step phase20-domain-run          experiments/phase20_domain.py --part run
step phase20-weighted-report     experiments/phase20_weighted.py --part report
step phase20-stability-report    experiments/phase20_stability.py --part report
step phase20-exclusion-report    experiments/phase20_exclusion.py --part report
step phase20-uncertainty-report  experiments/phase20_uncertainty.py --part report
step phase20-rank-report         experiments/phase20_rank.py --part report
step phase20-domain-report       experiments/phase20_domain.py --part report
step phase20-oj-report           experiments/phase20_oj.py --part report
step phase20-figure              experiments/phase20_figure.py --part figure
step phase20-figure-report       experiments/phase20_figure.py --part report
log "phase 20 done"

# Phase 21, the re-analysis of the five evaluations, runs no search and reads arms.jsonl and analysis.jsonl of
# Phases 12 and 14 to 17 and phase15/exploration.jsonl. phase21-tplreport took 5 h 37 min as measured.
# phase21_reanalysis.py --part check is not a step: it asserts the counts of the committed records and fails after
# new searches (REPLICATION.md, section 5.5). phase21-chronology reads the git history and logs/phaseNN_run.log at the
# repository root, which this chain does not write, and says "log not found" for each.
step phase21-metrics     experiments/phase21_reanalysis.py --part metrics --workers 3
step phase21-tplreport   experiments/phase21_reanalysis.py --part tplreport --workers 3
step phase21-report      experiments/phase21_reanalysis.py --part report
step phase21-chronology  experiments/phase21_chronology.py
log "phase 21 done"

# Phase 22, the reduced-form check recomputed with the stable version, runs no search. It reads the records of
# Phases 15, 16 and 17, of Phase 20 (weighted, exclusion, stability) and of Phase 21 (metrics, tplreport), so it comes
# last. The two run steps stop after 480 seconds by default and are meant to be launched again; the budget passed here
# is not reached (15 and 22 minutes as measured). phase22-stable-report reads defect_a_rows_v2.jsonl.
# phase22_checks/defect_b_ar_pinv.py is not a step: its rows depend on where its time budget stops it, and its part
# p17 appends to its file at each invocation (REPLICATION.md, section 5.4, step 18).
step phase22-defect-a       experiments/phase22_checks/defect_a_cf_deviation.py --part run --budget 100000
step phase22-stable-run     experiments/phase22_stable.py --part run --budget 100000
step phase22-stable-report  experiments/phase22_stable.py --part report
log "phase 22 done"

# Phase 24, the replication of the sixth evaluation with independent draws. It reads phase18/laws.json and, through
# the imports of phase18.py, the laws of Phases 12, 14 and 17, and no other record of an earlier phase. phase24-check
# draws the 1,152 samples and their fresh samples from the derived seeds and fails if two seeds coincide or two
# samples share an array. phase24-run makes 3,456 new searches on 1,152 samples and scores 5,040 candidate sets
# (36.6 h with 2 workers as measured); phase24-analyse computes the five baselines, the errors, the elasticity and
# the stable check and runs no search (34 min). phase24-expectations reads analysis.jsonl only.
# phase24.py --part known is not a step: it prints the same scoring on the records of Phase 18.
step phase24-check         experiments/phase24.py --part check
step phase24-run           experiments/phase24.py --part run --workers 2
step phase24-analyse       experiments/phase24.py --part analyse --workers 2
step phase24-report        experiments/phase24.py --part report
step phase24-expectations  experiments/phase24.py --part expectations
log "phase 24 done"

# Phase 26, the evaluation over the number of regressors d and the sample size n. phase26-laws draws the nine laws of
# each d again into experiments/phase26/laws.json: the draw is seeded (20261211 for the random laws, 20261212 for the
# laws outside the class) and reads phase18/laws.json and phase25/trial/random_laws.json to skip forms already used
# (1 h 11 min as logged). That a new draw gives the committed file was not checked; to run on the committed laws,
# restore the file before this step (git checkout -- experiments/phase26/laws.json), and the step then stops with
# "the laws are drawn once", which is recorded as a failure of the step, and the chain goes on. phase26-check draws
# the 1,944 samples and their fresh samples from their hashed seeds and fails if two seeds coincide or two samples
# share an array (it writes phase26/draws_check.md). phase26-run makes 7,776 new searches on 1,944 samples and
# scores the candidate sets (74.4 h of wall time as logged in phase26/logs/run.log, the first 376 samples with 3 workers in 22.2 h and the other 1,568 with 4 in 52.2 h; 274.9 worker-hours summed over the records); each search
# front is saved in phase26/search_cache/ as it ends, so a resumed run repeats no finished search. phase26-analyse
# computes the baselines and the errors and runs no search; phase26-expectations reads analysis.jsonl only.
step phase26-laws          experiments/phase26.py --part laws
step phase26-check         experiments/phase26.py --part check
step phase26-run           experiments/phase26.py --part run --workers 4
step phase26-analyse       experiments/phase26.py --part analyse --workers 4
step phase26-report        experiments/phase26.py --part report
step phase26-figures       experiments/phase26.py --part figures
step phase26-expectations  experiments/phase26.py --part expectations
log "phase 26 done"

# Phase 27, the evaluation over the strength of the instruments at d = 2 and n = 1,000. It runs the code of
# phase26.py and reads phase26/laws.json (its laws) and phase26/analysis.jsonl (the point pi = 1 of its report and
# figures), so it comes after Phase 26. phase27-check draws the 432 samples and their fresh samples and fails if two
# seeds coincide or two samples share an array; phase27-run makes 1,296 new searches (11.2 h of wall time with
# 4 workers as logged in phase27/logs/run.log; 44.6 worker-hours summed over the records), and its second pass runs the samples whose run raised twice in the first, as
# the job chain of the phase does (it does nothing when every sample is done). phase26-tables writes the record's
# tables of Phases 26 and 27 (paper/tables/curves_*.tex, curve_pi.tex, supp_curves_*.tex) from their analysis records.
step phase27-check         experiments/phase27.py --part check
step phase27-run           experiments/phase27.py --part run --workers 4
step phase27-run           experiments/phase27.py --part run --workers 4
step phase27-analyse       experiments/phase27.py --part analyse --workers 4
step phase27-report        experiments/phase27.py --part report
step phase27-figures       experiments/phase27.py --part figures
step phase27-expectations  experiments/phase27.py --part expectations
step phase26-tables        experiments/phase26_tables.py
step phase36-arms-table    experiments/phase36_arms_table.py
log "phase 27 done"

# Phase 28, the Engel curves with two regressors on ENIGH 2022 (data/enigh2022.csv, fetched above). It runs the code
# of phase26.py at d = 2 (library, searches, refits, baselines) and reads no record of another phase. phase28-count
# prints the design and writes nothing; phase28-run makes 72 new searches, three on each of 24 units (eight shares on
# all households and on each half of the sampling units), with the identification report on the eight whole-sample
# units (14.4 h with 1 worker as measured); each front is saved in phase28/search_cache/ as it ends. phase28-analyse
# computes the baselines, the functionals and the hold-out and runs no search (9 min). phase28-tables writes the
# record's tables (paper/tables/enigh2_main.tex, supp_enigh2_*.tex) and phase28-figure the figure, which was not fixed
# in advance (paper/figures/enigh2_food.pdf, phase28/enigh2_food.png, phase28/figure.json); both read the records only.
step phase28-count         experiments/phase28_enigh2.py --part count
step phase28-run           experiments/phase28_enigh2.py --part run --workers 1
step phase28-analyse       experiments/phase28_enigh2.py --part analyse --workers 1
step phase28-report        experiments/phase28_enigh2.py --part report
step phase28-tables        experiments/phase28_tables.py
step phase28-figure        experiments/phase28_figure.py
log "phase 28 done"

# Phase 29, the candidate records of Phases 26 and 27 and the exploration of selection rules on them; not specified
# in advance and not evidence. No step runs a search or needs Julia. phase29-records reads phase26/runs.jsonl,
# analysis.jsonl and laws.json and phase27/runs.jsonl and analysis.jsonl, draws each of the 2,376 samples again
# and writes phase29/candidates.jsonl, one line per sample with every candidate of P, its errors and its distance
# from the first step (1.7 h with 3 workers as measured; a file that git ignores: the repository holds its gzip
# copy, candidates.jsonl.gz, which this chain does not rewrite). phase29-verify refits the candidates of 12 samples
# from the fronts in phase26/search_cache and phase27/search_cache and compares them with the run records
# (5 min). phase29-rules prints the tables of the exploration to its log and writes no file.
step phase29-records       experiments/phase29_candidates.py --part records --workers 3
step phase29-verify        experiments/phase29_candidates.py --part verify --limit 12
step phase29-rules         experiments/phase29_rules.py
log "phase 29 done"

# Phase 30, the test of the distance rule (src/symiv/selection2.py) on new samples. It runs the code of phase26.py
# and of phase29_candidates.py, reads phase26/laws.json (its laws) and, for phase30-exploratory, the plain file
# phase29/candidates.jsonl of the step above, so it comes after Phases 26 and 29. phase30-exploratory writes the
# tables of the rule on the samples it was chosen on (phase30/exploratory.md; not evidence; a report without
# samples if phase29/candidates.jsonl is missing). phase30-check draws the 792 samples and their fresh samples and
# fails if two seeds coincide or if two samples, or one of them and a sample of Phases 26 and 27, share an array (it
# writes phase30/draws_check.md). phase30-run makes 2,376 new searches on 792 samples and, for each sample, the
# scoring and report of Phase 26, its analysis and the candidate record of Phase 29 (21.8 h of wall time with
# 3 workers as logged in phase30/logs/run.log; 62.7 worker-hours summed over the run records); each front is saved
# in phase30/search_cache as it ends, and a resumed run skips the samples that have a candidate record. The second
# phase30-run does nothing when every sample is done; the job chain of the phase repeats the run in the same way.
# phase30-analysis computes the selections, the verdicts and the seven expectations from candidates.jsonl
# (summary.md, expectations.md). The two tables of the record (Section 7.2) are set by hand from those two files.
step phase30-exploratory   experiments/phase30.py --part exploratory
step phase30-check         experiments/phase30.py --part check
step phase30-run           experiments/phase30.py --part run --workers 3
step phase30-run           experiments/phase30.py --part run --workers 3
step phase30-analysis      experiments/phase30.py --part analysis
log "phase 30 done"

# Phase 31, the test of the distance rule (src/symiv/selection2.py, unchanged) on new samples of the
# heteroskedastic cell, where the control-function condition of the first step fails. It runs the code of
# phase30.py, and through it that of phase26.py and of phase29_candidates.py, reads phase26/laws.json (its
# laws) and, for phase31-exploratory, the plain file phase29/candidates.jsonl, so it comes after Phases 26, 29
# and 30. phase31-exploratory writes the tables of the rule on the 324 heteroskedastic samples of Phase 26, which
# had been read (phase31/exploratory.md; not evidence). phase31-check draws the 216 samples and their fresh
# samples and fails if two seeds coincide, if two samples, or one of them and a sample of Phases 26, 27 and 30,
# share an array, or if the errors are not heteroskedastic as the cell says (it writes phase31/draws_check.md).
# phase31-run makes 648 new searches on 216 samples and, for each sample, the scoring and report of Phase 26,
# its analysis and the candidate record of Phase 29, by the loop of Phase 30 (8.7 h of wall time with 3 workers
# as logged in phase31/logs/run.log; 25.4 worker-hours summed over the run records); each front is saved in
# phase31/search_cache as it ends, and a resumed run skips the samples that have a candidate record. The second
# phase31-run does nothing when every sample is done; the job chain of the phase repeats the run in the same way.
# phase31-analysis computes the selections, the verdicts and the five expectations from candidates.jsonl
# (summary.md, expectations.md). The table of the record (Section 7.3) is set by hand from expectations.md.
step phase31-exploratory   experiments/phase31.py --part exploratory
step phase31-check         experiments/phase31.py --part check
step phase31-run           experiments/phase31.py --part run --workers 3
step phase31-run           experiments/phase31.py --part run --workers 3
step phase31-analysis      experiments/phase31.py --part analysis
log "phase 31 done"

# Phase 32, the distance rule on the saved candidates of the Engel curves with two regressors (Phase 28), after
# the fact. POST HOC: nothing in it was specified before the data were analysed, and it is a description, not a
# test. No step runs a search. phase32-records reads phase28/runs.jsonl and analysis.jsonl and the ENIGH file
# of Phase 28, refits the first step of each of the 24 runs from its recorded seed, computes the distance of
# every saved candidate from it and writes the two selections, the verdict, the functionals and the hold-out
# statistics to phase32/records.jsonl (95 s as summed over the records; a run with a record is skipped).
# phase32-report writes phase32/summary.md from those records only.
step phase32-records       experiments/phase32_enigh2_distance.py --part records
step phase32-report        experiments/phase32_enigh2_distance.py --part report
log "phase 32 done"

# Phase 33, which estimate to report where the distance verdict is not positive. EXPLORATORY: nothing in it was
# specified in advance, its samples are the used ones of Phases 26, 27, 30 and 31, and nothing it writes is
# evidence. No step runs a search. It reads phase26/laws.json and the candidate records of Phases 29, 30 and 31
# (phase29/candidates.jsonl or its gzip copy), so it comes after them. phase33-diag draws each of the 3,384
# samples again from its seed, refits the first step and the sieve, checks them against the candidate record and
# writes the diagnostics and the extended control functions to phase33/diag.jsonl (about 50 minutes with 2
# workers); phase33-lm2 adds the statistic LM2 (phase33/lm2.jsonl; about 12 minutes); phase33-nonpar draws 756
# exploratory samples of its own, first step only (phase33/nonpar.jsonl; not timed). The three skip the samples
# that have a record. phase33-rules, which must come last, chooses the constants of 21 rules on the samples of
# even seed index, scores them on the odd ones and writes every rule tried to phase33/exploratory.md (not timed).
step phase33-diag          experiments/phase33_explore.py --part diag --workers 2
step phase33-lm2           experiments/phase33_explore.py --part lm2 --workers 2
step phase33-nonpar        experiments/phase33_explore.py --part nonpar --workers 2
step phase33-rules         experiments/phase33_explore.py --part rules
log "phase 33 done"

# Phase 34, the test on new samples of the extended control function reported behind the test LM2 (the rule R3 of
# src/symiv/extcf.py, which the exploration of Phase 33 led to). Its specification is the docstring of
# phase34.py, which imports phase31.py (and through it phase30.py, phase26.py, phase27.py and
# phase29_candidates.py) and phase33_explore.py; it reads phase26/laws.json and, for phase34-exploratory, the
# candidate records of Phases 29, 30 and 31 and phase33/diag.jsonl and lm2.jsonl, so it comes after Phase 33.
# phase34-exploratory draws 810 exploratory samples (first step only) and writes the expectation functions on
# them and on the used candidate records (phase34/exploratory.md, exploratory_N.jsonl; not evidence).
# phase34-check draws the 4,536 samples and fresh samples of the design and fails if two share an array, if one
# shares an array with a sample of Phases 26, 27, 30 or 31 or with an exploratory draw of Phases 33 and 34, or if
# the error of a form is not what the form says (it writes phase34/draws_check.md; about 57 s). phase34-runN is
# Part N: 3,240 first-step samples under five forms of the error, no formula and no search (488 s with 3 workers;
# a sample with a record is skipped). phase34-run is Part F: 1,944 new searches on 648 samples in three cells and,
# for each sample, the scoring and report of Phase 26, its analysis, the candidate record of Phase 29 and its
# extension with LM2 and the extended control function, in one worker (25.0 h of wall time in one pass with 3
# workers as logged in phase34/logs/run.log; 72.5 worker-hours summed over the run records); each front is
# saved in phase34/search_cache as it ends, and a resumed run skips the samples that have a candidate record.
# The second phase34-run does nothing when every sample is done; the job chain of the phase repeats the run in
# the same way. phase34-analysis computes the reported estimates and the thirteen expectations from partN.jsonl
# and candidates.jsonl (summary.md, expectations.md). The table of the record (Section 7.4) is set by hand from
# expectations.md.
step phase34-exploratory   experiments/phase34.py --part exploratory
step phase34-check         experiments/phase34.py --part check
step phase34-runN          experiments/phase34.py --part runN --workers 3
step phase34-run           experiments/phase34.py --part run --workers 3
step phase34-run           experiments/phase34.py --part run --workers 3
step phase34-analysis      experiments/phase34.py --part analysis
log "phase 34 done"

# Phase 35, the extended first step of Phase 34 on the Engel curves with two regressors (Phase 28), after the
# fact and in an adapted form. POST HOC: nothing in it was specified before the data were analysed, and it is a
# description, not a test. No step runs a search and none needs Julia. It reads the ENIGH file of Phase 28,
# phase28/runs.jsonl and phase32/records.jsonl, so it comes after Phases 28 and 32; it imports
# phase32_enigh2_distance.py (and through it phase28_enigh2.py and phase25_common.py), phase29_candidates.py,
# src/symiv/extcf.py and selection2.py, and its toy design the generator of tests/test_multi_exog.py.
# phase35-check writes, for each of the 24 runs, whether the rule of Phase 34 can be applied as it is (it cannot:
# household size is exogenous and its first-stage residual is rounding noise) and no value of the test
# (phase35/check.jsonl; not timed). phase35-null is the calibration of the adapted test where the
# control-function condition holds: 1,200 draws on the regressors, instruments and sampling units of the
# application, with outcomes generated from the first-step fit of each run (phase35/null.jsonl and null.md,
# which states the rule by which the application is read; 3,010 s summed over the draws, about 25 minutes with 2
# workers; the wall time was not recorded). phase35-toy runs 320 samples of a toy design in which the condition
# holds exactly and writes null.md again (phase35/toy.jsonl; not timed). phase35-records applies the adapted
# test and estimate to the 24 runs (phase35/records.jsonl; 52 s as summed over the records); the script
# refuses this part without --adapted. The four skip what has a record. phase35-report, which comes after
# phase35-null because it reads the rate of rejections of the calibration, writes phase35/summary.md. In the
# committed history the first three steps and their records were committed before the fourth was run; a rerun
# cannot reproduce that order. The paragraphs of the record (Sections 7.4 to 7.6) are set by hand from summary.md
# and null.md.
step phase35-check         experiments/phase35_enigh2_extcf.py --part check
step phase35-null          experiments/phase35_enigh2_extcf.py --part null --workers 2
step phase35-toy           experiments/phase35_enigh2_extcf.py --part toy
step phase35-records       experiments/phase35_enigh2_extcf.py --part records --adapted
step phase35-report        experiments/phase35_enigh2_extcf.py --part report
log "phase 35 done"

# Phase 36, explorations on used samples: the strength of the instruments in conventional units, rules that try the
# listed forms before the searches, and intervals for an elasticity after the selection of a form. EXPLORATORY: every
# sample of the evaluations used here had been read before, nothing was specified in advance and nothing these steps
# write is evidence. No step runs a search and none needs Julia. They read the candidate records of Phases 29, 30, 31
# and 34, the analysis records of Phases 26, 27, 30, 31 and 34, the diagnostics of Phase 33 and, for phase36-onereg,
# arms.jsonl and analysis.jsonl of Phases 17, 18 and 24, so they come after all of those; phase36-enigh reads the
# ENIGH file of Phase 28. The records are in the subfolders listfirst, strength and inference of experiments/phase36:
# clear_results.py does not see them and they have no checksum, so move them aside by hand to start from scratch.
# phase36-strength-run draws the 4,032 samples again from their seeds and computes their first-stage statistics
# (not timed); phase36-enigh does it for the application; phase36-strength-report writes strength.md and cells.jsonl,
# and phase36-strength-table the record supplement's Table S101 (paper/tables/supp_strength.tex). phase36-load reads the
# candidate records into listfirst/cache.pkl, a derived file that git ignores and that has to be deleted when those
# records change; phase36-pairs compares the formulas of the pooled and of the listed selection (77 s);
# phase36-onereg applies the distance rule to the saved candidates of Phases 17, 18 and 24 (1,402 s); phase36-tables
# writes rules.jsonl and exploratory.md (213 s). phase36-verify checks the standard errors of the intervals on 200
# new draws of each of five configurations (127 s; the script's own default is 300); phase36-inference-run selects a
# form on one half of each of 168 samples and estimates it on the other (7,450 s with 2 workers) and reads the plain
# file phase29/candidates.jsonl of phase29-records; phase36-pseudo computes where the wrong forms converge (172 s),
# phase36-boot a bootstrap of the spline on nine samples (296 s), phase36-flags checks the true-form flags again, and
# phase36-inference-report writes results.md. The record's Table 2, the arms of Phase 26, is written with the tables of
# Phases 26 and 27 above. The steps that write one line per sample skip what has a record.
step phase36-strength-run       experiments/phase36_strength.py --part run
step phase36-enigh              experiments/phase36_strength.py --part enigh
step phase36-strength-report    experiments/phase36_strength.py --part report
step phase36-strength-table     experiments/phase36_strength_table.py
step phase36-load               experiments/phase36_listfirst.py --part load
step phase36-pairs              experiments/phase36_listfirst.py --part pairs
step phase36-onereg             experiments/phase36_listfirst.py --part onereg
step phase36-tables             experiments/phase36_listfirst.py --part tables
step phase36-verify             experiments/phase36_inference.py --part verify --reps 200
step phase36-inference-run      experiments/phase36_inference.py --part run --workers 2 --blocks 5
step phase36-pseudo             experiments/phase36_inference.py --part pseudo
step phase36-boot               experiments/phase36_inference.py --part boot
step phase36-flags              experiments/phase36_inference.py --part flags
step phase36-inference-report   experiments/phase36_inference.py --part report
# The one procedure (README 12.33), in this order: every candidate fitted with the control function (5.8 worker-hours), two
# tests of the selected formula, the procedure on 864 used samples, bootstrap intervals on 456 (4.2 worker-hours), and, post
# hoc, the Engel curves of Phase 28. No search; the fronts are those saved by the earlier phases. Also post hoc, after
# the size step: phase36-enigh-distance the distances of the formulas from the spline and the constants of food away from
# home, phase36-enigh-constants-boot their 100 resamples (neither timed), phase36-enigh-check the check of the
# control-function condition with a test of the moments alone (148 s), and phase36-enigh-weights the first step fitted
# with the survey weights and a bootstrap of the sampling units (497 s; the committed run used --boot 99, the script's
# default is 199); these four overwrite their records. Then phase36-enigh-table writes paper/tables/app_main.tex and
# supp_app.tex, which the paper no longer prints.
step phase36-pcf-run            experiments/phase36_pcf.py --part run --workers 2 --max-priority 3
step phase36-pcf-report         experiments/phase36_pcf.py --part report
step phase36-lf-run             experiments/phase36_pcf_lf.py --part run --workers 2
step phase36-lf-report          experiments/phase36_pcf_lf.py --part report
step phase36-lfg-run            experiments/phase36_pcf_lfg.py --part run --workers 2
step phase36-lfg-size           experiments/phase36_pcf_lfg.py --part size
step phase36-formula-run        experiments/phase36_formula.py --part run --workers 2 --indices 4
step phase36-formula-report     experiments/phase36_formula.py --part report
step phase36-pcf-boot-run       experiments/phase36_pcf_boot.py --part run --workers 2 --indices 4
step phase36-pcf-boot-report    experiments/phase36_pcf_boot.py --part report
step phase36-enigh-formula-run  experiments/phase36_enigh_formula.py --part run --workers 1
step phase36-enigh-formula-report experiments/phase36_enigh_formula.py --part report
step phase36-enigh-boot-run     experiments/phase36_enigh_boot.py --part run
step phase36-enigh-boot-report  experiments/phase36_enigh_boot.py --part report
step phase36-enigh-size-run     experiments/phase36_enigh_size.py --part run
step phase36-enigh-size-report  experiments/phase36_enigh_size.py --part report
step phase36-enigh-distance     experiments/phase36_enigh_distance.py
step phase36-enigh-constants-boot experiments/phase36_enigh_distance.py --part boot
step phase36-enigh-check        experiments/phase36_enigh_check.py
step phase36-enigh-weights      experiments/phase36_enigh_weights.py --boot 99
step phase36-enigh-table        experiments/phase36_enigh_table.py
log "phase 36 done"

# Phase 37, the evaluation of the one procedure (README 12.34) on 54 new laws and six designs, 972 samples, specified
# before any of them was drawn (commit d68748e). It runs three searches a sample, so it needs Julia. The laws are the
# committed files experiments/phase37/laws*.json: the program that drew them (phase37_laws.py) refuses to overwrite them,
# so it is not a step here, and clear_results.py lists them with the results, so they are restored from git when
# laws.json is missing. The run skips the samples that have a record; clear_results.py removes experiments/phase37/*.jsonl
# but not search_cache/, which has to be moved aside for the searches to be made again (otherwise the run reads the saved
# fronts: REPLICATION.md, section 5.5). One sample (d = 1, law a4, design hfs, seed index 2) fails in every pass, its
# outcome being infinite (REPLICATION.md, section 5.4, step 31), so phase37-run ends with a failure in the log and the
# analysis scores the other 971; run the chain again only if other samples are missing. phase37_tables.py refuses an
# incomplete run: phase37-laws-table writes the tables of the laws (supp_new_laws.tex), phase37-tables
# the tables of the supplement from the 971 samples (new_*.tex, supp_new_bylaw.tex), phase37-figures its two figures, and
# phase37-posthoc the analysis after the fact (posthoc.md; supp_new_posthoc.tex, no longer printed). None of these four was timed. Also post
# hoc, phase37-snr the results by the signal-to-noise ratio of the law (snr.md, supp_snr.tex; about 10 s). Development,
# post hoc: phase37-checkn draws one new sample of n = 32,000 per law with one or two regressors and per design (72) and
# applies the check of the control-function condition and Hansen's J of the sieve (232 s, no search). It skips the samples
# that have a record in experiments/phase37/cfdev/checkn.jsonl, which clear_results.py does not see: move that folder
# aside by hand to start from scratch. The development on the 971 samples (phase37_cfdev.py, then phase37_splinej.py;
# 12.4 worker-hours with 3 workers, then 534 s; no search) is not a step of this chain: it was computed after the
# results had been read, by the jobs of REPLICATION.md, section 5.4, step 31. Its records are committed in the same
# folder; where they are present, phase37-cfdev-tables writes supp_cfdev_*.tex (no longer printed in the supplement) from them (about
# 11 s), and otherwise the step is skipped and the committed tables are kept. After a rerun of the searches, run the
# development again first, or move the folder aside.
[ -f experiments/phase37/laws.json ] || git checkout -- experiments/phase37/laws.json experiments/phase37/laws_d1.json \
    experiments/phase37/laws_d2.json experiments/phase37/laws_d3.json || log "phase37: restore experiments/phase37/laws*.json"
step phase37-count              experiments/phase37.py --part count
step phase37-check              experiments/phase37.py --part check
step phase37-run                experiments/phase37.py --part run --workers 3
step phase37-analysis           experiments/phase37.py --part analysis
step phase37-laws-table         experiments/phase37_tables.py --laws
step phase37-tables             experiments/phase37_tables_971.py
step phase37-figures            experiments/phase37_figures.py
step phase37-posthoc            experiments/phase37_posthoc.py
step phase37-snr                experiments/phase37_snr.py
step phase37-checkn             experiments/phase37_checkn.py
if [ -f experiments/phase37/cfdev/records.jsonl ] && [ -f experiments/phase37/cfdev/splinej.jsonl ]; then
    step phase37-cfdev-tables   experiments/phase37_cfdev_tables.py
else
    log "phase37-cfdev-tables skipped: no development records in experiments/phase37/cfdev"
fi
log "phase 37 done"

# Phase 38, the procedure with a check of its condition (README, section 11) on 72 new laws and seven designs, 792
# samples, specified before any of them was drawn (commit aa290ce). It runs searches on every sample, so it needs
# Julia. The laws are the committed files experiments/phase38/laws*.json: the program that drew them
# (phase38_laws.py) refuses to overwrite them, so it is not a step here, and clear_results.py lists them with the
# results, so they are restored from git when laws.json is missing. The run skips the samples whose records are all
# on disk and reuses the saved searches of a sample that was interrupted; clear_results.py removes
# experiments/phase38/*.jsonl but not search_cache/, which has to be moved aside for the searches to be made
# again. The committed run took 47.7 hours of wall time with 3 workers on a 4-core laptop, about 12.3 of them in
# hibernation or standby (126.5 worker-hours summed over its records; REPLICATION.md, section 3.3). One sample
# (d = 2, law a4, design hfs5, seed index 0) fails in every pass, in the step of the spline's intervals of its
# further computations (extras.jsonl; REPLICATION.md, section 5.4, step 32), so phase38-run tries it twice and ends with an
# error code (logged as FAILED: phase38-run), and the analysis scores the other 791; run the chain again only if
# other samples are missing. phase38-tables, written after the results had been read, writes the tables of the
# paper from the samples that have all their records (second_*.tex and supp_second_*.tex, in the
# supplement; not timed).
[ -f experiments/phase38/laws.json ] || git checkout -- experiments/phase38/laws.json experiments/phase38/laws_d1.json \
    experiments/phase38/laws_d2.json experiments/phase38/laws_d3.json || log "phase38: restore experiments/phase38/laws*.json"
step phase38-count              experiments/phase38.py --part count
step phase38-check              experiments/phase38.py --part check
step phase38-run                experiments/phase38.py --part run --workers 3
step phase38-analysis           experiments/phase38.py --part analysis
step phase38-tables             experiments/phase38_tables.py
log "phase 38 done"

# Phase 39, the procedure with the check on three public samples of household budgets (README, section 11),
# specified before any model was fitted on them (commit a9d7ea9). It runs searches, so it needs Julia. Its data are
# not in the repository and fetch_data.py does not download them: REPLICATION.md, section 2, says which files to
# put in data/candidates/engel95_bck2007, engel_bdp1998 and engel_shiw_bn2015. Where one of the three files is
# missing the steps are skipped. The run skips the units that have a record, and reads the fronts of the searches
# from experiments/phase39/search_cache where they are, so that with the committed fronts in place it repeats
# everything but the searches; move that folder aside for the searches to be made again (they are not reproducible
# from their seeds). The committed run took 66 minutes with 3 workers for its 36 units, with no error, and six of
# its seven expectations hold (README, section 12.36). Its records are written to experiments/phase39/.
# phase39-tables, written after the results had been read, writes the tables of the paper from the 36 records
# (engel_*.tex and supp_engel_*.tex, of which the supplement prints engel_main, engel_expectations and supp_engel_halves; not timed).
if [ -f data/candidates/engel95_bck2007/engel95.csv ] && [ -f data/candidates/engel_bdp1998/bdp-data.asc ] \
    && [ -f data/candidates/engel_shiw_bn2015/bn-data.csv ]; then
    step phase39-count          experiments/phase39.py --part count
    step phase39-run            experiments/phase39.py --part run --workers 3
    step phase39-analysis       experiments/phase39.py --part analysis
    step phase39-tables         experiments/phase39_tables.py
else
    log "phase 39 skipped: its data files are not in data/candidates"
fi
log "phase 39 done"

# Phase 40, after the results of Phases 37 and 38 had been read (README, sections 12.37 and 12.38). The development
# comparison (post hoc; not evidence) draws the samples of the two phases again, reads their saved fronts and refits
# every variant of what could be reported, with the rivals and the intervals: 18.1 worker-hours with 2 workers in the
# committed run. The study of the two tests and the check at fixed forms was specified before it was run (commit
# ab7031f): 238 cells, 160,400 replications, 11.1 hours of one process. Neither makes a search. Both skip what has
# a record. The tables scripts write the tables dev_*.tex, size_*.tex and region_main.tex of paper/tables;
# phase39-shape and phase37-figures-se are post hoc diagnostics from records.
step phase40-dev37          experiments/phase40_dev.py --design 37 --part run --workers 2
step phase40-dev38          experiments/phase40_dev.py --design 38 --part run --workers 2
step phase40-pooled         experiments/phase40_dev.py --design 37 --part pooled --workers 2
step phase40-dev-report     experiments/phase40_dev.py --part report
step phase40-size-count     experiments/phase40_size.py --part count
step phase40-size-run       experiments/phase40_size.py --part run
step phase40-size-report    experiments/phase40_size.py --part report
step phase40-tables         experiments/phase40_tables.py
step phase40-size-tables    experiments/phase40_size_tables.py
step phase40-region-tables  experiments/phase40_region_tables.py
step phase40-region-se      experiments/phase40_region_se.py
step phase39-shape          experiments/phase39_shape.py
step phase37-figures-se     experiments/phase37_figures_se.py
log "phase 40 done"

# Phase 41, the Monte Carlo study calibrated to the three household samples of Phase 39 and the application again
# (README, section 12.39), specified before any replication of its design was run (commit d66de54). It needs the
# three data files of Phase 39 and, for the searches, Julia; where a file is missing the steps are skipped. The
# committed run took 38 minutes for the 15 units of the application and 25.4 hours for the 9,600 replications, with
# 3 workers; none failed. The run skips what has a record. The records of the Monte Carlo are committed compressed
# (experiments/phase41/mc.jsonl.gz): where the plain file is absent and the compressed one is there, the first step
# restores it, so that with the committed records in place nothing is run again; clear_results.py removes both.
# The fronts of the searches of the application are read from experiments/phase41/app_cache where they are.
# phase41-expect scores the 18 expectations; phase41-shape (not part of the specification) fits the units of the
# application again from the saved fronts; phase41-tables, written after the results had been read, writes the
# tables calib_*.tex and engel2_*.tex of paper/tables.
if [ -f data/candidates/engel95_bck2007/engel95.csv ] && [ -f data/candidates/engel_bdp1998/bdp-data.asc ] \
    && [ -f data/candidates/engel_shiw_bn2015/bn-data.csv ]; then
    if [ ! -f experiments/phase41/mc.jsonl ] && [ -f experiments/phase41/mc.jsonl.gz ]; then
        "$PY" -c "import gzip,shutil; shutil.copyfileobj(gzip.open('experiments/phase41/mc.jsonl.gz','rb'), open('experiments/phase41/mc.jsonl','wb'))" \
            >> "$LOGS/phase41-restore.out.log" 2>> "$LOGS/phase41-restore.err.log"
    fi
    step phase41-count          experiments/phase41.py --part count
    step phase41-app            experiments/phase41.py --part app --workers 3
    step phase41-run            experiments/phase41.py --part run --workers 3
    step phase41-report         experiments/phase41.py --part report
    step phase41-expect         experiments/phase41_expect.py
    step phase41-shape          experiments/phase41_shape.py --workers 3
    step phase41-tables         experiments/phase41_tables.py
else
    log "phase 41 skipped: its data files are not in data/candidates"
fi
log "phase 41 done"

# Phase 42, the Monte Carlo study with two regressors calibrated to the household survey of Phase 28 and the
# applications with more resamples (README, section 12.40), specified before any replication of its design was run
# (commit 3c68a7f). It needs data/enigh2022.csv (fetched above), the three data files of Phase 39, the fronts of the
# application of Phase 41 (experiments/phase41/app_cache) and, for the searches, Julia; where a file is missing the
# steps are skipped. The committed run took 41.5 hours of wall time for the 4,020 units of the Monte Carlo and 6.2 for
# the 11 units of the applications, with 3 workers (the wall time includes pauses of the machine; the records sum to
# 124.5 and 11.5 worker-hours); none failed in the Monte Carlo. Every part skips what has a record. phase42-app runs
# the food share of the survey and the three Engel samples and ends with an error on the seven other shares (an error
# of the code of the specification, which is kept as committed: a KeyError on the calibration file); phase42-shares
# runs those seven with the same app_task (experiments/phase42_shares.py, committed before any result was read).
# phase42-expect scores the 18 and 5 expectations; phase42-tables, written after the results had been read, writes
# the tables of the paper (paper/tables/multi_*.tex) and experiments/phase42/facts.md.
if [ -f data/enigh2022.csv ] && [ -f data/candidates/engel95_bck2007/engel95.csv ] \
    && [ -f data/candidates/engel_bdp1998/bdp-data.asc ] && [ -f data/candidates/engel_shiw_bn2015/bn-data.csv ]; then
    step phase42-count          experiments/phase42.py --part count
    step phase42-run            experiments/phase42.py --part run --workers 3
    step phase42-app            experiments/phase42.py --part app --workers 3
    step phase42-shares-check   experiments/phase42_shares.py --check
    step phase42-shares         experiments/phase42_shares.py --workers 3
    step phase42-report         experiments/phase42.py --part report
    step phase42-expect         experiments/phase42_expect.py
    step phase42-tables         experiments/phase42_tables.py
else
    log "phase 42 skipped: data/enigh2022.csv or the data files of Phase 39 are missing"
fi
log "phase 42 done"

# Phase 44, the study of the procedure with its searches in every replication against rivals that choose a
# polynomial's degree by AIC and by cross-validation, averages over degrees, a choice among the templates and
# ablations without the tests, on truths away from the additive form and on samples drawn from the survey, specified
# before any replication of its design was run (commit 48f9c12). It needs what Phase 42 needs, the records of the
# applications of Phase 42 (experiments/phase42/app.jsonl) and experiments/phase44/calibration.json (committed with
# the specification); where one is missing the steps are skipped. 52 cells and 17,411 units; the committed run took
# 71.9 hours with 3 workers (215 worker-hours). The records of its Monte Carlo are committed compressed
# (experiments/phase44/mc.jsonl.gz, the plain file is above the size limit of the host): where the plain file is
# absent and the compressed one is there, the first step restores it, so that with the committed records in place
# nothing is run again; clear_results.py removes both. Every part skips what has a record, but for the 11 units of the applications, its last block: if
# the run is started again during or after that block they are computed again and written a second time (the same
# numbers, the seeds are fixed; phase44_tables.py keeps the last). phase44-expect scores the expectations H1 to H13;
# phase44-tables writes paper/tables/p44_*.tex, three figures and experiments/phase44/facts.md, with --partial
# because it otherwise reads the records only after the job chain has written experiments/phase44/logs/chain_done.txt;
# phase44-main-tables cuts the compact tables of the main text, paper/tables/p44_main_*.tex, from those tables and
# reads no record.
if [ -f data/enigh2022.csv ] && [ -f data/candidates/engel95_bck2007/engel95.csv ] \
    && [ -f data/candidates/engel_bdp1998/bdp-data.asc ] && [ -f data/candidates/engel_shiw_bn2015/bn-data.csv ] \
    && [ -f experiments/phase42/app.jsonl ] && [ -f experiments/phase44/calibration.json ]; then
    if [ ! -f experiments/phase44/mc.jsonl ] && [ -f experiments/phase44/mc.jsonl.gz ]; then
        "$PY" -c "import gzip,shutil; shutil.copyfileobj(gzip.open('experiments/phase44/mc.jsonl.gz','rb'), open('experiments/phase44/mc.jsonl','wb'))" \
            >> "$LOGS/phase44-restore.out.log" 2>> "$LOGS/phase44-restore.err.log"
    fi
    step phase44-count          experiments/phase44.py --part count
    step phase44-run            experiments/phase44.py --part run --workers 3
    step phase44-report         experiments/phase44.py --part report
    step phase44-expect         experiments/phase44_expect.py
    step phase44-tables         experiments/phase44_tables.py --partial
    step phase44-main-tables    experiments/phase44_main_tables.py
else
    log "phase 44 skipped: a data file, the records of the applications of Phase 42 or the calibration of Phase 44 is missing"
fi
log "phase 44 done"

# Phase 45, an application specified before any wave other than 2022 was read (commit e44d92c): the bias of the
# consumer price index read from the drift of the food Engel curve, Mexico 2016 to 2024, with the linear form tested
# and replaced by the procedure. fetch_waves downloads the household summary tables of the waves of 2016, 2018, 2020
# and 2024 of the survey and the consumer price indices of the cities from INEGI (public files, no account; it
# skips what is there) and writes data/inpc_state_wave.csv; it needs data/enigh2022.csv, which fetch_data.py
# writes. Where a file is missing after it the steps are skipped. Nine units (five waves pooled without and with
# the searches, the pooled sample without 2020, a placebo on the 2022 wave, and each wave alone); a unit resumes from
# its checkpoint of resamples (experiments/phase45/ckpt). phase45-expect scores the decision rule and the
# expectations X1 to X3; phase45-tables writes the tables of the paper from the records.
if [ -f data/enigh2022.csv ]; then
    step phase45-fetch          experiments/fetch_waves.py
fi
if [ -f data/enigh2016.csv ] && [ -f data/enigh2018.csv ] && [ -f data/enigh2020.csv ] && [ -f data/enigh2022.csv ] \
    && [ -f data/enigh2024.csv ] && [ -f data/inpc_state_wave.csv ]; then
    step phase45-count          experiments/phase45.py --part count
    step phase45-run            experiments/phase45.py --part run --workers 3
    step phase45-report         experiments/phase45.py --part report
    step phase45-expect         experiments/phase45_expect.py
    step phase45-tables         experiments/phase45_tables.py
else
    log "phase 45 skipped: a wave of the survey or the price indices are missing"
fi
log "phase 45 done; all done"
