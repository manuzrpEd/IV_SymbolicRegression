#!/usr/bin/env bash
# Reruns every experiment stage behind README section 12, in order (REPLICATION.md, section 5.4). Linux, macOS, Git Bash.
# Phases 2 to 11 are the experiments on which the method was developed; Phase 12 is the confirmatory evaluation;
# Phase 13 analyses the runs of Phase 12 further and repeats the searches of 152 of them; Phase 14 is the
# second evaluation specified in advance (laws outside the formula class, 708 new searches); Phase 15 is the
# third (the report with a reduced-form check, 512 new searches); Phase 16 is the fourth (the amended report at
# a larger sample and with an intermediate instrument, 384 new searches); Phase 17, last, is the fifth (the amended
# report on thirty-two new laws with four baselines, 1,420 new searches), with the size of the report's test, the
# sensitivity to three tuning constants and the functionals of the food-at-home Engel curve on ENIGH 2022.
# Every script skips the runs already in its output file, so the chain is resumable: after an interruption, run it again.
# To start from scratch, first run:   python replication/clear_results.py --yes      (or --move-to DIR)
# From a terminal:                     bash replication/run_all.sh
# Detached:                            nohup bash replication/run_all.sh > /dev/null 2>&1 &
# Progress: experiments/phase4/logs/run_all.out.log; each step writes experiments/phase4/logs/<step>.out.log and .err.log.
# About 62 hours on a 4-core laptop for Phases 2 to 10, one process per step, up to about 95 more for Phase 11,
# about 28 more for Phase 12 and about 11 more for Phase 13, then about 7 for Phase 14, about 4 for Phase 15, about 4 for Phase 16 and about 34 for Phase 17 (REPLICATION.md, section 3.3). Phases 3 and 4 can instead be run as two shards side by side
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
log "phase 17 done; all done"
