@echo off
rem Reruns every experiment stage behind README section 12, in order (REPLICATION.md, section 5.4). Windows.
rem Phases 2 to 11 are the experiments on which the method was developed; Phase 12 is the confirmatory evaluation;
rem Phase 13 analyses the runs of Phase 12 further and repeats the searches of 152 of them; Phase 14 is the
rem second evaluation specified in advance (laws outside the formula class, 708 new searches); Phase 15 is the
rem third (the report with a reduced-form check, 512 new searches); Phase 16 is the fourth (the amended report at
rem a larger sample and with an intermediate instrument, 384 new searches); Phase 17 is the fifth (the amended
rem report on thirty-two new laws with four baselines, 1,420 new searches), with the size of the report's test, the
rem sensitivity to three tuning constants and the functionals of the food-at-home Engel curve on ENIGH 2022.
rem Phase 18 is the sixth evaluation (three searches pooled with the templates against the simpler candidate sets,
rem 2,560 new searches on 512 samples), with the scoring of its fifteen expectations; Phase 19 audits the report
rem numerically on 216 runs of Phase 17 and studies the size and power of three statistics; Phase 20 is the
rem robustness of the applications (six new searches on ENIGH 2022); Phase 21 analyses the records of the five
rem earlier evaluations again; Phase 22 recomputes the reduced-form check with a stable version; Phase 24
rem repeats the sixth evaluation on samples that share no draws (3,456 new searches on 1,152 samples), with the
rem scoring of its six expectations; Phase 26 is the evaluation over the number of regressors and the sample size
rem (7,776 new searches on 1,944 samples), with the scoring of its eight expectations; Phase 27 the evaluation over
rem the strength of the instruments at two regressors (1,296 new searches on 432 samples), with the scoring of its
rem six expectations and the record's tables of both; Phase 28 the Engel curves with two regressors on
rem ENIGH 2022 (72 new searches), with the record's tables and figure; Phase 29 the records of every candidate of
rem Phases 26 and 27 with its error and the exploration of selection rules on them (no search; not specified in
rem advance); Phase 30 the test on new samples of the selection rule and the verdict that use the distance from
rem the first step (2,376 new searches on 792 samples), with the scoring of its seven expectations; Phase 31
rem the test of the same rule on new samples of the heteroskedastic cell, where the control-function condition
rem fails (648 new searches on 216 samples), with the scoring of its five expectations; Phase 32 the same
rem rule applied after the fact to the saved candidates of Phase 28 (no search; not specified in advance); Phase 33
rem an exploration on used samples of which estimate to report where the verdict of that rule is not positive (no
rem search; not specified in advance; not evidence); Phase 34 the test on new samples of what it led to, the
rem control-function regression extended with products of first-stage residuals and instruments and reported behind
rem a test of the control-function condition (3,240 first-step samples without search and 1,944 new searches on 648
rem samples), with the scoring of its thirteen expectations; Phase 35 that extended first step applied
rem after the fact, in an adapted form, to the Engel curves of Phase 28, with a calibration of its test on the
rem design of the application (no search; not specified in advance; not a test); Phase 36 explorations on
rem used samples of rules that try the listed forms first, of the strength of the instruments in conventional
rem units and of intervals after the selection, and the one procedure built on the control function on used samples
rem and, post hoc, on the Engel curves of Phase 28 (no search; not specified in advance; not evidence); Phase 37,
rem the evaluation of that procedure on 54 new laws and six designs (2,916 new searches on 972 samples), with
rem the scoring of its ten expectations, the tables and figures of the paper, an analysis after the fact, the results by
rem the signal-to-noise ratio of the law (post hoc), a check of the control-function condition at n = 32,000
rem (development, post hoc; no search) and, where the development records are present, the tables of the development.
rem Phase 38, a second evaluation specified before any of its samples was drawn: the procedure with a check of its
rem condition on 72 new laws and seven designs (792 samples, with their searches), with the scoring of its fourteen
rem expectations and the tables of the paper; and Phase 39, last, the procedure with the check on three public
rem samples of household budgets,
rem specified before any model was fitted on them (36 units, with their searches), which runs only where its data
rem files are in data\candidates (REPLICATION.md, section 2).
rem Phase 23
rem (an exploratory diagnosis) and Phase 25 (development trials on trial seeds) are not steps.
rem Phases 2 to 17 run in the order of their numbers; the steps of Phases 18 to 22 are in the order of what each reads,
rem and those of Phases 24 and 26 to 39 come last. The steps of Phases 18 to 22, 24 and 26 to 39 were added after those
rem phases were specified (after they were written, for Phases 32, 33, 35 and 36), and the chain was not executed with them.
rem Every script skips the runs already in its output file, so the chain is resumable: after an interruption, run it again.
rem To start from scratch, first run:   python replication\clear_results.py --yes      (or --move-to DIR)
rem From a terminal:                     replication\run_all.cmd
rem Detached, so it survives the terminal closing:
rem   powershell -Command "Start-Process cmd.exe -ArgumentList '/c','replication\run_all.cmd' -WindowStyle Hidden"
rem Progress: experiments\phase4\logs\run_all.out.log; each step writes experiments\phase4\logs\<step>.out.log and .err.log.
rem About 62 hours on a 4-core laptop for Phases 2 to 10, one process per step, up to about 95 more for Phase 11,
rem about 28 more for Phase 12 and about 11 more for Phase 13, then about 7 for Phase 14, about 4 for Phase 15, about 4 for Phase 16, about 34 for Phase 17,
rem about 30 for Phase 18 with 3 workers, about 32 worker-hours for Phase 19, about 12 for Phase 20, about 6 for Phase 21
rem under one for Phase 22, about 37 for Phase 24 with 2 workers, about 1.2 for the laws of Phase 26 and then
rem about 75 for its run and analysis (74.4 h for the run, of which the first 22.2 with 3 workers and the other 52.2
rem with 4, and 41 minutes for the analysis), about 11.3 for Phase 27 with 4 workers (11.2 h and 8 minutes),
rem about 14.5 for Phase 28 with 1 worker, about 1.7 for Phase 29 with 3 workers, about 21.8 for Phase 30 with
rem 3 workers, about 8.7 for Phase 31 with 3 workers, 95 seconds for Phase 32, about 1.0 for Phase 33 with 2 workers,
rem about 25.2 for Phase 34 with 3 workers, about 25 minutes for Phase 35 with 2 workers, 7,450 seconds with 2
rem workers and 1,402 with one for the two long steps of its explorations and 5.8 and 4.2 worker-hours for the two
rem long steps of its procedure built on the control function for Phase 36, and about 30.7 hours with 3 workers
rem for Phase 37 (80.9 worker-hours summed over its run records; REPLICATION.md, section 3.3), about 47.7 hours of
rem wall time with 3 workers for Phase 38 (about 12.3 of them with the laptop in hibernation or standby; 126.5
rem worker-hours summed over its records) and 66 minutes with 3 workers for Phase 39.
rem Phases 3 and 4 can
rem instead be run as two shards side by side
rem (REPLICATION.md, section 5.4); the later steps then continue from here.
cd /d "%~dp0.."
set LOGS=experiments\phase4\logs
if not exist %LOGS% mkdir %LOGS%
set PY=.venv\Scripts\python.exe
echo %date% %time% run_all started >> %LOGS%\run_all.out.log

%PY% -u experiments\fetch_data.py >> %LOGS%\fetch.out.log 2>> %LOGS%\fetch.err.log
echo %date% %time% data fetched >> %LOGS%\run_all.out.log

%PY% -u experiments\phase2.py --part main >> %LOGS%\phase2.out.log 2>> %LOGS%\phase2.err.log
%PY% -u experiments\phase2.py --part sensitivity >> %LOGS%\phase2.out.log 2>> %LOGS%\phase2.err.log
%PY% -u experiments\phase2_report.py > %LOGS%\phase2-report.out.log 2> %LOGS%\phase2-report.err.log
echo %date% %time% phase 2 done >> %LOGS%\run_all.out.log

%PY% -u experiments\phase3.py >> %LOGS%\phase3.out.log 2>> %LOGS%\phase3.err.log
%PY% -u experiments\phase3_report.py > %LOGS%\phase3-report.out.log 2> %LOGS%\phase3-report.err.log
echo %date% %time% phase 3 done >> %LOGS%\run_all.out.log

%PY% -u experiments\phase4.py --grid breadth nscale nomax cf >> %LOGS%\phase4-search.out.log 2>> %LOGS%\phase4-search.err.log
%PY% -u experiments\phase4.py --grid headline >> %LOGS%\phase4-headline.out.log 2>> %LOGS%\phase4-headline.err.log
%PY% -u experiments\phase4_analysis.py --workers 8 >> %LOGS%\phase4-analysis.out.log 2>> %LOGS%\phase4-analysis.err.log
%PY% -u experiments\phase4_analysis.py --separation --workers 8 >> %LOGS%\phase4-separation.out.log 2>> %LOGS%\phase4-separation.err.log
%PY% -u experiments\phase4_report.py > %LOGS%\phase4-report.out.log 2> %LOGS%\phase4-report.err.log
echo %date% %time% phase 4 done >> %LOGS%\run_all.out.log

%PY% -u experiments\phase5_inference.py --workers 8 >> %LOGS%\phase5-inference.out.log 2>> %LOGS%\phase5-inference.err.log
%PY% -u experiments\phase5_split.py --workers 8 >> %LOGS%\phase5-split.out.log 2>> %LOGS%\phase5-split.err.log
%PY% -u experiments\phase5_identification.py --workers 8 >> %LOGS%\phase5-identification.out.log 2>> %LOGS%\phase5-identification.err.log
%PY% -u experiments\phase5_discrete.py > %LOGS%\phase5-discrete.out.log 2> %LOGS%\phase5-discrete.err.log
%PY% -u experiments\phase5_report.py > %LOGS%\phase5-report.out.log 2> %LOGS%\phase5-report.err.log
echo %date% %time% phase 5 done >> %LOGS%\run_all.out.log

%PY% -u experiments\phase6_simulated.py --part search >> %LOGS%\phase6-search.out.log 2>> %LOGS%\phase6-search.err.log
%PY% -u experiments\phase6_simulated.py --part analyze --workers 8 >> %LOGS%\phase6-analyze.out.log 2>> %LOGS%\phase6-analyze.err.log
%PY% -u experiments\phase6_simulated.py --part report > %LOGS%\phase6-report.out.log 2> %LOGS%\phase6-report.err.log
%PY% -u experiments\phase6_ak.py > %LOGS%\phase6-ak.out.log 2> %LOGS%\phase6-ak.err.log
%PY% -u experiments\phase6_engel.py --data data\engel95.csv > %LOGS%\phase6-engel.out.log 2> %LOGS%\phase6-engel.err.log
%PY% -u experiments\phase6_engel.py --synthetic > %LOGS%\phase6-engel-synthetic.out.log 2> %LOGS%\phase6-engel-synthetic.err.log
echo %date% %time% phase 6 done >> %LOGS%\run_all.out.log

%PY% -u experiments\phase7_budget.py --part search >> %LOGS%\phase7-search.out.log 2>> %LOGS%\phase7-search.err.log
%PY% -u experiments\phase7_budget.py --part analyze --workers 8 >> %LOGS%\phase7-analysis.out.log 2>> %LOGS%\phase7-analysis.err.log
%PY% -u experiments\phase7_budget.py --part report > %LOGS%\phase7-report.out.log 2> %LOGS%\phase7-report.err.log
echo %date% %time% phase 7 done >> %LOGS%\run_all.out.log

%PY% -u experiments\phase8_commonscale.py --workers 8 >> %LOGS%\phase8-commonscale.out.log 2>> %LOGS%\phase8-commonscale.err.log
%PY% -u experiments\phase8_commonscale.py --report > %LOGS%\phase8-commonscale-report.out.log 2> %LOGS%\phase8-commonscale-report.err.log
%PY% -u experiments\phase8_hetero.py --part search >> %LOGS%\phase8-hetero-search.out.log 2>> %LOGS%\phase8-hetero-search.err.log
%PY% -u experiments\phase8_hetero.py --part analyze --workers 8 >> %LOGS%\phase8-hetero-analysis.out.log 2>> %LOGS%\phase8-hetero-analysis.err.log
%PY% -u experiments\phase8_hetero.py --part report > %LOGS%\phase8-hetero-report.out.log 2> %LOGS%\phase8-hetero-report.err.log
%PY% -u experiments\phase8_sandwich.py > %LOGS%\phase8-sandwich.out.log 2> %LOGS%\phase8-sandwich.err.log
echo %date% %time% phase 8 done >> %LOGS%\run_all.out.log

%PY% -u experiments\phase9.py --part search >> %LOGS%\phase9-search.out.log 2>> %LOGS%\phase9-search.err.log
%PY% -u experiments\phase9.py --part analyze --workers 8 >> %LOGS%\phase9-analysis.out.log 2>> %LOGS%\phase9-analysis.err.log
%PY% -u experiments\phase9.py --part report > %LOGS%\phase9-report.out.log 2> %LOGS%\phase9-report.err.log
echo %date% %time% phase 9 done >> %LOGS%\run_all.out.log

%PY% -u experiments\phase10_enigh.py >> %LOGS%\phase10-enigh.out.log 2>> %LOGS%\phase10-enigh.err.log
%PY% -u experiments\phase10_enigh.py --holdout >> %LOGS%\phase10-enigh-holdout.out.log 2>> %LOGS%\phase10-enigh-holdout.err.log
%PY% -u experiments\phase10_oj.py --part run --specs promo cross >> %LOGS%\phase10-oj.out.log 2>> %LOGS%\phase10-oj.err.log
%PY% -u experiments\phase10_oj.py --part independence >> %LOGS%\phase10-oj-independence.out.log 2>> %LOGS%\phase10-oj-independence.err.log
%PY% -u experiments\phase10_oj.py --part report >> %LOGS%\phase10-oj-report.out.log 2>> %LOGS%\phase10-oj-report.err.log
echo %date% %time% phase 10 done >> %LOGS%\run_all.out.log

%PY% -u experiments\phase11_checks.py --part figure critical holdout bic bic_verdicts bic_ar optimizer optimizer_set >> %LOGS%\phase11-checks.out.log 2>> %LOGS%\phase11-checks.err.log
%PY% -u experiments\phase11_checks.py --part optimizer_set --runs 64 >> %LOGS%\phase11-checks.out.log 2>> %LOGS%\phase11-checks.err.log
%PY% -u experiments\phase11_checks.py --part optimizer_set --runs 16 >> %LOGS%\phase11-checks.out.log 2>> %LOGS%\phase11-checks.err.log
%PY% -u experiments\phase11_checks.py --part report > %LOGS%\phase11-checks-report.out.log 2> %LOGS%\phase11-checks-report.err.log
%PY% -u experiments\phase11_arms.py --part compute --workers 3 >> %LOGS%\phase11-arms.out.log 2>> %LOGS%\phase11-arms.err.log
%PY% -u experiments\phase11_arms.py --part report > %LOGS%\phase11-arms-report.out.log 2> %LOGS%\phase11-arms-report.err.log
%PY% -u experiments\phase11_calibrated.py --part A >> %LOGS%\phase11-calibrated-A.out.log 2>> %LOGS%\phase11-calibrated-A.err.log
%PY% -u experiments\phase11_calibrated.py --part B >> %LOGS%\phase11-calibrated-B.out.log 2>> %LOGS%\phase11-calibrated-B.err.log
%PY% -u experiments\phase11_calibrated.py --report > %LOGS%\phase11-calibrated-report.out.log 2> %LOGS%\phase11-calibrated-report.err.log
%PY% -u experiments\phase11_rerun.py --part p2 p3 >> %LOGS%\phase11-rerun.out.log 2>> %LOGS%\phase11-rerun.err.log
%PY% -u experiments\phase11_rerun_report.py > %LOGS%\phase11-rerun-report.out.log 2> %LOGS%\phase11-rerun-report.err.log
%PY% -u experiments\phase11_oj.py --part run >> %LOGS%\phase11-oj.out.log 2>> %LOGS%\phase11-oj.err.log
%PY% -u experiments\phase11_oj.py --part report > %LOGS%\phase11-oj-report.out.log 2> %LOGS%\phase11-oj-report.err.log
echo %date% %time% phase 11 done >> %LOGS%\run_all.out.log

%PY% -u experiments\phase12.py --part laws > %LOGS%\phase12-laws.out.log 2> %LOGS%\phase12-laws.err.log
%PY% -u experiments\phase12.py --part search >> %LOGS%\phase12-search.out.log 2>> %LOGS%\phase12-search.err.log
%PY% -u experiments\phase12.py --part compute --workers 3 >> %LOGS%\phase12-compute.out.log 2>> %LOGS%\phase12-compute.err.log
%PY% -u experiments\phase12.py --part report > %LOGS%\phase12-report.out.log 2> %LOGS%\phase12-report.err.log
%PY% -u experiments\phase12_inference.py --workers 3 >> %LOGS%\phase12-inference.out.log 2>> %LOGS%\phase12-inference.err.log
%PY% -u experiments\phase12_inference.py --report > %LOGS%\phase12-inference-report.out.log 2> %LOGS%\phase12-inference-report.err.log
%PY% -u experiments\phase12_oracle.py > %LOGS%\phase12-oracle.out.log 2> %LOGS%\phase12-oracle.err.log
%PY% -u experiments\phase12_enigh.py >> %LOGS%\phase12-enigh.out.log 2>> %LOGS%\phase12-enigh.err.log
%PY% -u experiments\phase12_apps.py --part run --workers 5 >> %LOGS%\phase12-apps.out.log 2>> %LOGS%\phase12-apps.err.log
%PY% -u experiments\phase12_apps.py --part report > %LOGS%\phase12-apps-report.out.log 2> %LOGS%\phase12-apps-report.err.log
%PY% -u experiments\phase12_ak.py > %LOGS%\phase12-ak.out.log 2> %LOGS%\phase12-ak.err.log
%PY% -u experiments\phase11_checks.py --part figure > %LOGS%\phase12-figure.out.log 2> %LOGS%\phase12-figure.err.log
%PY% -u experiments\phase12_tables.py > %LOGS%\phase12-tables.out.log 2> %LOGS%\phase12-tables.err.log
echo %date% %time% phase 12 done >> %LOGS%\run_all.out.log

%PY% -u experiments\phase13_decomp.py > %LOGS%\phase13-decomp.out.log 2> %LOGS%\phase13-decomp.err.log
%PY% -u experiments\phase13_band.py --workers 3 >> %LOGS%\phase13-band.out.log 2>> %LOGS%\phase13-band.err.log
%PY% -u experiments\phase13_band.py --variant Jplus2 --workers 2 >> %LOGS%\phase13-band-Jplus2.out.log 2>> %LOGS%\phase13-band-Jplus2.err.log
%PY% -u experiments\phase13_band.py --variant J10 --workers 2 >> %LOGS%\phase13-band-J10.out.log 2>> %LOGS%\phase13-band-J10.err.log
%PY% -u experiments\phase13_band.py --report > %LOGS%\phase13-band-report.out.log 2> %LOGS%\phase13-band-report.err.log
%PY% -u experiments\phase13_untrimmed.py --workers 2 >> %LOGS%\phase13-untrimmed.out.log 2>> %LOGS%\phase13-untrimmed.err.log
%PY% -u experiments\phase13_untrimmed.py --report > %LOGS%\phase13-untrimmed-report.out.log 2> %LOGS%\phase13-untrimmed-report.err.log
%PY% -u experiments\phase13_selfcheck.py --workers 2 >> %LOGS%\phase13-selfcheck.out.log 2>> %LOGS%\phase13-selfcheck.err.log
%PY% -u experiments\phase13_selfcheck.py --report > %LOGS%\phase13-selfcheck-report.out.log 2> %LOGS%\phase13-selfcheck-report.err.log
%PY% -u experiments\phase13_poolreport.py --workers 2 >> %LOGS%\phase13-poolreport.out.log 2>> %LOGS%\phase13-poolreport.err.log
%PY% -u experiments\phase13_poolreport.py --report > %LOGS%\phase13-poolreport-report.out.log 2> %LOGS%\phase13-poolreport-report.err.log
%PY% -u experiments\phase13_plainsr.py > %LOGS%\phase13-plainsr.out.log 2> %LOGS%\phase13-plainsr.err.log
%PY% -u experiments\phase13_formulaband.py --workers 2 >> %LOGS%\phase13-formulaband.out.log 2>> %LOGS%\phase13-formulaband.err.log
%PY% -u experiments\phase13_formulaband.py --report > %LOGS%\phase13-formulaband-report.out.log 2> %LOGS%\phase13-formulaband-report.err.log
%PY% -u experiments\phase13_weight.py > %LOGS%\phase13-weight.out.log 2> %LOGS%\phase13-weight.err.log
%PY% -u experiments\phase13_reruns.py --workers 2 >> %LOGS%\phase13-reruns.out.log 2>> %LOGS%\phase13-reruns.err.log
%PY% -u experiments\phase13_reruns.py --report > %LOGS%\phase13-reruns-report.out.log 2> %LOGS%\phase13-reruns-report.err.log
%PY% -u experiments\phase13_fullset.py --workers 2 >> %LOGS%\phase13-fullset.out.log 2>> %LOGS%\phase13-fullset.err.log
%PY% -u experiments\phase13_fullset.py --report > %LOGS%\phase13-fullset-report.out.log 2> %LOGS%\phase13-fullset-report.err.log
%PY% -u experiments\phase13_conditions.py --part conditions --workers 2 >> %LOGS%\phase13-conditions.out.log 2>> %LOGS%\phase13-conditions.err.log
%PY% -u experiments\phase13_conditions.py --part unguarded --workers 2 >> %LOGS%\phase13-unguarded.out.log 2>> %LOGS%\phase13-unguarded.err.log
%PY% -u experiments\phase13_conditions.py --report > %LOGS%\phase13-conditions-report.out.log 2> %LOGS%\phase13-conditions-report.err.log
%PY% -u experiments\phase13_guards.py > %LOGS%\phase13-guards.out.log 2> %LOGS%\phase13-guards.err.log
%PY% -u experiments\phase13_union.py --workers 2 >> %LOGS%\phase13-union.out.log 2>> %LOGS%\phase13-union.err.log
%PY% -u experiments\phase13_union.py --report > %LOGS%\phase13-union-report.out.log 2> %LOGS%\phase13-union-report.err.log
echo %date% %time% phase 13 done >> %LOGS%\run_all.out.log

rem phase14-laws draws the laws of the second evaluation again into experiments\phase14\laws.json. The draw is seeded
rem (20261207 and 20261208), so it gives the committed file; it takes tens of minutes. If laws.json is in place (it was
rem not cleared, or the chain is resumed) the step stops with "the laws are drawn once" in its error log, and the chain
rem goes on with the file as it is.
%PY% -u experiments\phase14.py --part laws > %LOGS%\phase14-laws.out.log 2> %LOGS%\phase14-laws.err.log
%PY% -u experiments\phase14.py --part run --workers 3 >> %LOGS%\phase14-run.out.log 2>> %LOGS%\phase14-run.err.log
%PY% -u experiments\phase14.py --part analyse --workers 3 >> %LOGS%\phase14-analyse.out.log 2>> %LOGS%\phase14-analyse.err.log
%PY% -u experiments\phase14.py --part report > %LOGS%\phase14-report.out.log 2> %LOGS%\phase14-report.err.log
%PY% -u experiments\phase14_tables.py > %LOGS%\phase14-tables.out.log 2> %LOGS%\phase14-tables.err.log
echo %date% %time% phase 14 done >> %LOGS%\run_all.out.log

rem phase15-laws writes the laws of the third evaluation again into experiments\phase15\laws.json. The draw is seeded
rem (20261215), so it gives the committed file; it takes seconds. If laws.json is in place (it was not cleared, or the
rem chain is resumed) the step stops with "the laws are written once" in its error log, and the chain goes on with the
rem file as it is. phase15-exploration reads the records of Phases 12 and 14 (phase12\arms.jsonl, phase14\arms.jsonl)
rem and phase15-enigh reads phase12\apps_enigh.jsonl and data\enigh2022.csv, so both come after those phases; neither
rem runs a search.
%PY% -u experiments\phase15.py --part laws > %LOGS%\phase15-laws.out.log 2> %LOGS%\phase15-laws.err.log
%PY% -u experiments\phase15.py --part run --workers 3 >> %LOGS%\phase15-run.out.log 2>> %LOGS%\phase15-run.err.log
%PY% -u experiments\phase15.py --part analyse --workers 3 >> %LOGS%\phase15-analyse.out.log 2>> %LOGS%\phase15-analyse.err.log
%PY% -u experiments\phase15.py --part report > %LOGS%\phase15-report.out.log 2> %LOGS%\phase15-report.err.log
%PY% -u experiments\phase15_tables.py > %LOGS%\phase15-tables.out.log 2> %LOGS%\phase15-tables.err.log
%PY% -u experiments\phase15_exploration.py --workers 3 > %LOGS%\phase15-exploration.out.log 2> %LOGS%\phase15-exploration.err.log
%PY% -u experiments\phase15_enigh.py > %LOGS%\phase15-enigh.out.log 2> %LOGS%\phase15-enigh.err.log
echo %date% %time% phase 15 done >> %LOGS%\run_all.out.log

rem Phase 16 draws no laws: it reads experiments\phase15\laws.json, so it comes after phase15-laws. phase16-run makes
rem 384 new searches and scores them; phase16-analyse and phase16-report run no search. phase16-tables writes
rem paper\sections\fourth-results.tex.
%PY% -u experiments\phase16.py --part run --workers 3 >> %LOGS%\phase16-run.out.log 2>> %LOGS%\phase16-run.err.log
%PY% -u experiments\phase16.py --part analyse --workers 3 >> %LOGS%\phase16-analyse.out.log 2>> %LOGS%\phase16-analyse.err.log
%PY% -u experiments\phase16.py --part report > %LOGS%\phase16-report.out.log 2> %LOGS%\phase16-report.err.log
%PY% -u experiments\phase16_tables.py > %LOGS%\phase16-tables.out.log 2> %LOGS%\phase16-tables.err.log
echo %date% %time% phase 16 done >> %LOGS%\run_all.out.log

rem phase17-laws draws the thirty-two laws of the fifth evaluation again into experiments\phase17\laws.json. The draw is
rem seeded (20261220) and has no screening, so it gives the committed file; it takes seconds. If laws.json is in place
rem (it was not cleared, or the chain is resumed) the step stops with "the laws are drawn once" in its error log, and
rem the chain goes on with the file as it is. phase17-run makes 1,420 new searches (1,740 with the distilled fronts of
rem two cells) and scores them; phase17-analyse computes the check, the four baselines and the other candidate sets
rem and runs no search (it is slow at n = 8,000, where kernel IV takes minutes per run). The size study
rem (phase17-size-*) simulates its own samples and reads no record. The sensitivity study (phase17-sens-*) reads the
rem fronts of phase17\runs.jsonl, so it comes after phase17-run. phase17-enigh-search makes three searches on
rem data\enigh2022.csv; phase17-enigh-analyse also reads phase10\enigh.json and phase12\apps_enigh.jsonl, so it comes
rem after those phases. phase17-tables writes paper\sections\fifth-*.tex from the files of all four and comes last.
%PY% -u experiments\phase17.py --part laws > %LOGS%\phase17-laws.out.log 2> %LOGS%\phase17-laws.err.log
%PY% -u experiments\phase17.py --part run --workers 3 >> %LOGS%\phase17-run.out.log 2>> %LOGS%\phase17-run.err.log
%PY% -u experiments\phase17.py --part analyse --workers 3 >> %LOGS%\phase17-analyse.out.log 2>> %LOGS%\phase17-analyse.err.log
%PY% -u experiments\phase17.py --part report > %LOGS%\phase17-report.out.log 2> %LOGS%\phase17-report.err.log
%PY% -u experiments\phase17_size.py --part run --workers 1 >> %LOGS%\phase17-size-run.out.log 2>> %LOGS%\phase17-size-run.err.log
%PY% -u experiments\phase17_size.py --part report > %LOGS%\phase17-size-report.out.log 2> %LOGS%\phase17-size-report.err.log
%PY% -u experiments\phase17_sensitivity.py --part run --workers 3 >> %LOGS%\phase17-sens-run.out.log 2>> %LOGS%\phase17-sens-run.err.log
%PY% -u experiments\phase17_sensitivity.py --part report > %LOGS%\phase17-sens-report.out.log 2> %LOGS%\phase17-sens-report.err.log
%PY% -u experiments\phase17_enigh.py --part search >> %LOGS%\phase17-enigh-search.out.log 2>> %LOGS%\phase17-enigh-search.err.log
%PY% -u experiments\phase17_enigh.py --part analyse >> %LOGS%\phase17-enigh-analyse.out.log 2>> %LOGS%\phase17-enigh-analyse.err.log
%PY% -u experiments\phase17_enigh.py --part report > %LOGS%\phase17-enigh-report.out.log 2> %LOGS%\phase17-enigh-report.err.log
%PY% -u experiments\phase17_tables.py > %LOGS%\phase17-tables.out.log 2> %LOGS%\phase17-tables.err.log
echo %date% %time% phase 17 done >> %LOGS%\run_all.out.log

rem phase18-laws draws the twenty-eight laws of the sixth evaluation again into experiments\phase18\laws.json (the
rem four textbook laws are not drawn). The draw is seeded (20261222, 20261223) and is expected to give the committed
rem file; the script's docstring gives 73 minutes with 3 workers. It reads the laws of Phases 12, 14 and 17, so it comes
rem after their laws steps. If laws.json is in place the step stops with "the laws are drawn once", in its error
rem log, and the chain goes on with the file as it is. phase18-run makes 2,560 new searches on 512
rem samples and scores 5,056 candidate sets (28.0 h with 3 workers as measured); phase18-analyse computes the six
rem baselines, the errors and the whole-set verdicts and runs no search. phase18-stable recomputes the reduced-form
rem check with the stable version; phase18-expectations scores the fifteen expectations from summary.md, the records
rem and stable_check.jsonl, and reads the git history, so it comes after phase18-report and phase18-stable.
rem phase18-byseed also reads arms.jsonl of Phases 12 and 14 to 17.
%PY% -u experiments\phase18.py --part laws > %LOGS%\phase18-laws.out.log 2> %LOGS%\phase18-laws.err.log
%PY% -u experiments\phase18.py --part run --workers 3 >> %LOGS%\phase18-run.out.log 2>> %LOGS%\phase18-run.err.log
%PY% -u experiments\phase18.py --part analyse --workers 3 >> %LOGS%\phase18-analyse.out.log 2>> %LOGS%\phase18-analyse.err.log
%PY% -u experiments\phase18.py --part report > %LOGS%\phase18-report.out.log 2> %LOGS%\phase18-report.err.log
%PY% -u experiments\phase18_expectations.py --part stable >> %LOGS%\phase18-stable.out.log 2>> %LOGS%\phase18-stable.err.log
%PY% -u experiments\phase18_expectations.py --part report > %LOGS%\phase18-expectations.out.log 2> %LOGS%\phase18-expectations.err.log
%PY% -u experiments\phase18_byseed.py > %LOGS%\phase18-byseed.out.log 2> %LOGS%\phase18-byseed.err.log
echo %date% %time% phase 18 done >> %LOGS%\run_all.out.log

rem Phase 19, the numerical audits, runs no search. phase19-stat-sets, phase19-fullset-run and phase19-audit-run
rem read 216 runs of Phase 17 (phase17\arms.jsonl, analysis.jsonl), so they come after phase17-analyse;
rem phase19-stat-size simulates 4,800 samples of its own and reads no record. About 32 worker-hours in all as measured
rem (2.0, 10.6, 3.6 and 15.9); the number of workers of the original runs was not recorded, 3 is the scripts' default.
%PY% -u experiments\phase19_stat.py --part sets --workers 3 >> %LOGS%\phase19-stat-sets.out.log 2>> %LOGS%\phase19-stat-sets.err.log
%PY% -u experiments\phase19_stat.py --part size --workers 3 >> %LOGS%\phase19-stat-size.out.log 2>> %LOGS%\phase19-stat-size.err.log
%PY% -u experiments\phase19_stat.py --part report > %LOGS%\phase19-stat-report.out.log 2> %LOGS%\phase19-stat-report.err.log
%PY% -u experiments\phase19_fullset.py --part run --workers 3 >> %LOGS%\phase19-fullset-run.out.log 2>> %LOGS%\phase19-fullset-run.err.log
%PY% -u experiments\phase19_fullset.py --part report > %LOGS%\phase19-fullset-report.out.log 2> %LOGS%\phase19-fullset-report.err.log
%PY% -u experiments\phase19_audit.py --part run --workers 3 >> %LOGS%\phase19-audit-run.out.log 2>> %LOGS%\phase19-audit-run.err.log
%PY% -u experiments\phase19_audit.py --part report > %LOGS%\phase19-audit-report.out.log 2> %LOGS%\phase19-audit-report.err.log
echo %date% %time% phase 19 done >> %LOGS%\run_all.out.log

rem Phase 20, the robustness of the applications. The ENIGH steps read data\enigh2022.csv and the fronts of
rem phase17\enigh_use.json, so they come after phase17-enigh-analyse; phase20-rank-run reads data\ak91.dta and records
rem of Phases 4, 5 and 12; phase20-oj-run reads the orange-juice file and records of Phases 11 and 12.
rem phase20-weighted-search makes one weighted search and phase20-stability-search five unseeded ones; a search whose
rem front is saved is not made again. The two --only arguments give the units of the committed records: without them
rem phase20-weighted-run bootstraps all four cells and phase20-exclusion-quad computes all 17 units.
rem phase20-uncertainty-run reads the pooled set of stability.jsonl. phase20-domain-run reads the records of the
rem weighted, stability, exclusion and orange-juice steps, so it comes after them, and the report of phase20_oj.py
rem reads domain.jsonl, so the reports come after it. phase20-figure reads stability.jsonl and weighted.jsonl and writes
rem paper\figures\enigh_food_forms.pdf. About 12 hours summed over the units as measured; the number of workers of the
rem original runs was not recorded, 2 is the example of the scripts' docstrings.
%PY% -u experiments\phase20_weighted.py --part search >> %LOGS%\phase20-weighted-search.out.log 2>> %LOGS%\phase20-weighted-search.err.log
%PY% -u experiments\phase20_weighted.py --part run --workers 2 --only analyse boot:UW >> %LOGS%\phase20-weighted-run.out.log 2>> %LOGS%\phase20-weighted-run.err.log
%PY% -u experiments\phase20_stability.py --part search >> %LOGS%\phase20-stability-search.out.log 2>> %LOGS%\phase20-stability-search.err.log
%PY% -u experiments\phase20_stability.py --part run --workers 2 >> %LOGS%\phase20-stability-run.out.log 2>> %LOGS%\phase20-stability-run.err.log
%PY% -u experiments\phase20_exclusion.py --part run --workers 2 >> %LOGS%\phase20-exclusion-run.out.log 2>> %LOGS%\phase20-exclusion-run.err.log
%PY% -u experiments\phase20_exclusion.py --part quad --only lin:-1 lin:-2 sq:+1 sq:+2 >> %LOGS%\phase20-exclusion-quad.out.log 2>> %LOGS%\phase20-exclusion-quad.err.log
%PY% -u experiments\phase20_uncertainty.py --part run --workers 2 >> %LOGS%\phase20-uncertainty-run.out.log 2>> %LOGS%\phase20-uncertainty-run.err.log
%PY% -u experiments\phase20_rank.py --part run --workers 2 >> %LOGS%\phase20-rank-run.out.log 2>> %LOGS%\phase20-rank-run.err.log
%PY% -u experiments\phase20_oj.py --part run --workers 2 >> %LOGS%\phase20-oj-run.out.log 2>> %LOGS%\phase20-oj-run.err.log
%PY% -u experiments\phase20_oj.py --part audit >> %LOGS%\phase20-oj-audit.out.log 2>> %LOGS%\phase20-oj-audit.err.log
%PY% -u experiments\phase20_domain.py --part run > %LOGS%\phase20-domain-run.out.log 2> %LOGS%\phase20-domain-run.err.log
%PY% -u experiments\phase20_weighted.py --part report > %LOGS%\phase20-weighted-report.out.log 2> %LOGS%\phase20-weighted-report.err.log
%PY% -u experiments\phase20_stability.py --part report > %LOGS%\phase20-stability-report.out.log 2> %LOGS%\phase20-stability-report.err.log
%PY% -u experiments\phase20_exclusion.py --part report > %LOGS%\phase20-exclusion-report.out.log 2> %LOGS%\phase20-exclusion-report.err.log
%PY% -u experiments\phase20_uncertainty.py --part report > %LOGS%\phase20-uncertainty-report.out.log 2> %LOGS%\phase20-uncertainty-report.err.log
%PY% -u experiments\phase20_rank.py --part report > %LOGS%\phase20-rank-report.out.log 2> %LOGS%\phase20-rank-report.err.log
%PY% -u experiments\phase20_domain.py --part report > %LOGS%\phase20-domain-report.out.log 2> %LOGS%\phase20-domain-report.err.log
%PY% -u experiments\phase20_oj.py --part report > %LOGS%\phase20-oj-report.out.log 2> %LOGS%\phase20-oj-report.err.log
%PY% -u experiments\phase20_figure.py --part figure > %LOGS%\phase20-figure.out.log 2> %LOGS%\phase20-figure.err.log
%PY% -u experiments\phase20_figure.py --part report > %LOGS%\phase20-figure-report.out.log 2> %LOGS%\phase20-figure-report.err.log
echo %date% %time% phase 20 done >> %LOGS%\run_all.out.log

rem Phase 21, the re-analysis of the five evaluations, runs no search and reads arms.jsonl and analysis.jsonl of
rem Phases 12 and 14 to 17 and phase15\exploration.jsonl. phase21-tplreport took 5 h 37 min as measured.
rem phase21_reanalysis.py --part check is not a step: it asserts the counts of the committed records and fails after
rem new searches (REPLICATION.md, section 5.5). phase21-chronology reads the git history and logs\phaseNN_run.log at the
rem repository root, which this chain does not write, and says "log not found" for each.
%PY% -u experiments\phase21_reanalysis.py --part metrics --workers 3 >> %LOGS%\phase21-metrics.out.log 2>> %LOGS%\phase21-metrics.err.log
%PY% -u experiments\phase21_reanalysis.py --part tplreport --workers 3 >> %LOGS%\phase21-tplreport.out.log 2>> %LOGS%\phase21-tplreport.err.log
%PY% -u experiments\phase21_reanalysis.py --part report > %LOGS%\phase21-report.out.log 2> %LOGS%\phase21-report.err.log
%PY% -u experiments\phase21_chronology.py > %LOGS%\phase21-chronology.out.log 2> %LOGS%\phase21-chronology.err.log
echo %date% %time% phase 21 done >> %LOGS%\run_all.out.log

rem Phase 22, the reduced-form check recomputed with the stable version, runs no search. It reads the records of
rem Phases 15, 16 and 17, of Phase 20 (weighted, exclusion, stability) and of Phase 21 (metrics, tplreport), so it comes
rem last. The two run steps stop after 480 seconds by default and are meant to be launched again; the budget passed here
rem is not reached (15 and 22 minutes as measured). phase22-stable-report reads defect_a_rows_v2.jsonl.
rem phase22_checks\defect_b_ar_pinv.py is not a step: its rows depend on where its time budget stops it, and its part
rem p17 appends to its file at each invocation (REPLICATION.md, section 5.4, step 18).
%PY% -u experiments\phase22_checks\defect_a_cf_deviation.py --part run --budget 100000 >> %LOGS%\phase22-defect-a.out.log 2>> %LOGS%\phase22-defect-a.err.log
%PY% -u experiments\phase22_stable.py --part run --budget 100000 >> %LOGS%\phase22-stable-run.out.log 2>> %LOGS%\phase22-stable-run.err.log
%PY% -u experiments\phase22_stable.py --part report > %LOGS%\phase22-stable-report.out.log 2> %LOGS%\phase22-stable-report.err.log
echo %date% %time% phase 22 done >> %LOGS%\run_all.out.log

rem Phase 24, the replication of the sixth evaluation with independent draws. It reads phase18\laws.json and, through
rem the imports of phase18.py, the laws of Phases 12, 14 and 17, and no other record of an earlier phase. phase24-check
rem draws the 1,152 samples and their fresh samples from the derived seeds and fails if two seeds coincide or two
rem samples share an array. phase24-run makes 3,456 new searches on 1,152 samples and scores 5,040 candidate sets
rem (36.6 h with 2 workers as measured); phase24-analyse computes the five baselines, the errors, the elasticity and
rem the stable check and runs no search (34 min). phase24-expectations reads analysis.jsonl only.
rem phase24.py --part known is not a step: it prints the same scoring on the records of Phase 18.
%PY% -u experiments\phase24.py --part check > %LOGS%\phase24-check.out.log 2> %LOGS%\phase24-check.err.log
%PY% -u experiments\phase24.py --part run --workers 2 >> %LOGS%\phase24-run.out.log 2>> %LOGS%\phase24-run.err.log
%PY% -u experiments\phase24.py --part analyse --workers 2 >> %LOGS%\phase24-analyse.out.log 2>> %LOGS%\phase24-analyse.err.log
%PY% -u experiments\phase24.py --part report > %LOGS%\phase24-report.out.log 2> %LOGS%\phase24-report.err.log
%PY% -u experiments\phase24.py --part expectations > %LOGS%\phase24-expectations.out.log 2> %LOGS%\phase24-expectations.err.log
echo %date% %time% phase 24 done >> %LOGS%\run_all.out.log

rem Phase 26, the evaluation over the number of regressors d and the sample size n. phase26-laws draws the nine laws of
rem each d again into experiments\phase26\laws.json: the draw is seeded (20261211 for the random laws, 20261212 for the
rem laws outside the class) and reads phase18\laws.json and phase25\trial\random_laws.json to skip forms already used
rem (1 h 11 min as logged). That a new draw gives the committed file was not checked; to run on the committed laws,
rem restore the file before this step (git checkout -- experiments/phase26/laws.json), and the step then stops with
rem "the laws are drawn once" in its error log, and the chain goes on. phase26-check draws the 1,944 samples and their
rem fresh samples from their hashed seeds and fails if two seeds coincide or two samples share an array (it writes
rem phase26\draws_check.md). phase26-run makes 7,776 new searches on 1,944 samples and scores the candidate sets
rem (74.4 h of wall time as logged in phase26\logs\run.log, the first 376 samples with 3 workers in 22.2 h and the other 1,568 with 4 in 52.2 h; 274.9 worker-hours summed over the records); each search front is saved in
rem phase26\search_cache\ as it ends, so a resumed run repeats no finished search. phase26-analyse computes the
rem baselines and the errors and runs no search; phase26-expectations reads analysis.jsonl only.
%PY% -u experiments\phase26.py --part laws > %LOGS%\phase26-laws.out.log 2> %LOGS%\phase26-laws.err.log
%PY% -u experiments\phase26.py --part check > %LOGS%\phase26-check.out.log 2> %LOGS%\phase26-check.err.log
%PY% -u experiments\phase26.py --part run --workers 4 >> %LOGS%\phase26-run.out.log 2>> %LOGS%\phase26-run.err.log
%PY% -u experiments\phase26.py --part analyse --workers 4 >> %LOGS%\phase26-analyse.out.log 2>> %LOGS%\phase26-analyse.err.log
%PY% -u experiments\phase26.py --part report > %LOGS%\phase26-report.out.log 2> %LOGS%\phase26-report.err.log
%PY% -u experiments\phase26.py --part figures > %LOGS%\phase26-figures.out.log 2> %LOGS%\phase26-figures.err.log
%PY% -u experiments\phase26.py --part expectations > %LOGS%\phase26-expectations.out.log 2> %LOGS%\phase26-expectations.err.log
echo %date% %time% phase 26 done >> %LOGS%\run_all.out.log

rem Phase 27, the evaluation over the strength of the instruments at d = 2 and n = 1,000. It runs the code of
rem phase26.py and reads phase26\laws.json (its laws) and phase26\analysis.jsonl (the point pi = 1 of its report and
rem figures), so it comes after Phase 26. phase27-check draws the 432 samples and their fresh samples and fails if two
rem seeds coincide or two samples share an array; phase27-run makes 1,296 new searches (11.2 h of wall time with
rem 4 workers as logged in phase27\logs\run.log; 44.6 worker-hours summed over the records), and its second pass runs the samples whose run raised twice in the first, as
rem the job chain of the phase does (it does nothing when every sample is done). phase26-tables writes the record's
rem tables of Phases 26 and 27 (paper\tables\curves_*.tex, curve_pi.tex, supp_curves_*.tex) from their analysis records.
%PY% -u experiments\phase27.py --part check > %LOGS%\phase27-check.out.log 2> %LOGS%\phase27-check.err.log
%PY% -u experiments\phase27.py --part run --workers 4 >> %LOGS%\phase27-run.out.log 2>> %LOGS%\phase27-run.err.log
%PY% -u experiments\phase27.py --part run --workers 4 >> %LOGS%\phase27-run.out.log 2>> %LOGS%\phase27-run.err.log
%PY% -u experiments\phase27.py --part analyse --workers 4 >> %LOGS%\phase27-analyse.out.log 2>> %LOGS%\phase27-analyse.err.log
%PY% -u experiments\phase27.py --part report > %LOGS%\phase27-report.out.log 2> %LOGS%\phase27-report.err.log
%PY% -u experiments\phase27.py --part figures > %LOGS%\phase27-figures.out.log 2> %LOGS%\phase27-figures.err.log
%PY% -u experiments\phase27.py --part expectations > %LOGS%\phase27-expectations.out.log 2> %LOGS%\phase27-expectations.err.log
%PY% -u experiments\phase26_tables.py > %LOGS%\phase26-tables.out.log 2> %LOGS%\phase26-tables.err.log
%PY% -u experiments\phase36_arms_table.py > %LOGS%\phase36-arms-table.out.log 2> %LOGS%\phase36-arms-table.err.log
echo %date% %time% phase 27 done >> %LOGS%\run_all.out.log

rem Phase 28, the Engel curves with two regressors on ENIGH 2022 (data\enigh2022.csv, fetched above). It runs the code
rem of phase26.py at d = 2 (library, searches, refits, baselines) and reads no record of another phase. phase28-count
rem prints the design and writes nothing; phase28-run makes 72 new searches, three on each of 24 units (eight shares on
rem all households and on each half of the sampling units), with the identification report on the eight whole-sample
rem units (14.4 h with 1 worker as measured); each front is saved in phase28\search_cache\ as it ends. phase28-analyse
rem computes the baselines, the functionals and the hold-out and runs no search (9 min). phase28-tables writes the
rem record's tables (paper\tables\enigh2_main.tex, supp_enigh2_*.tex) and phase28-figure the figure, which was not fixed
rem in advance (paper\figures\enigh2_food.pdf, phase28\enigh2_food.png, phase28\figure.json); both read the records only.
%PY% -u experiments\phase28_enigh2.py --part count > %LOGS%\phase28-count.out.log 2> %LOGS%\phase28-count.err.log
%PY% -u experiments\phase28_enigh2.py --part run --workers 1 >> %LOGS%\phase28-run.out.log 2>> %LOGS%\phase28-run.err.log
%PY% -u experiments\phase28_enigh2.py --part analyse --workers 1 >> %LOGS%\phase28-analyse.out.log 2>> %LOGS%\phase28-analyse.err.log
%PY% -u experiments\phase28_enigh2.py --part report > %LOGS%\phase28-report.out.log 2> %LOGS%\phase28-report.err.log
%PY% -u experiments\phase28_tables.py > %LOGS%\phase28-tables.out.log 2> %LOGS%\phase28-tables.err.log
%PY% -u experiments\phase28_figure.py > %LOGS%\phase28-figure.out.log 2> %LOGS%\phase28-figure.err.log
echo %date% %time% phase 28 done >> %LOGS%\run_all.out.log

rem Phase 29, the candidate records of Phases 26 and 27 and the exploration of selection rules on them; not specified
rem in advance and not evidence. No step runs a search or needs Julia. phase29-records reads phase26\runs.jsonl,
rem analysis.jsonl and laws.json and phase27\runs.jsonl and analysis.jsonl, draws each of the 2,376 samples again
rem and writes phase29\candidates.jsonl, one line per sample with every candidate of P, its errors and its distance
rem from the first step (1.7 h with 3 workers as measured; a file that git ignores: the repository holds its gzip
rem copy, candidates.jsonl.gz, which this chain does not rewrite). phase29-verify refits the candidates of 12 samples
rem from the fronts in phase26\search_cache and phase27\search_cache and compares them with the run records
rem (5 min). phase29-rules prints the tables of the exploration to its log and writes no file.
%PY% -u experiments\phase29_candidates.py --part records --workers 3 >> %LOGS%\phase29-records.out.log 2>> %LOGS%\phase29-records.err.log
%PY% -u experiments\phase29_candidates.py --part verify --limit 12 >> %LOGS%\phase29-verify.out.log 2>> %LOGS%\phase29-verify.err.log
%PY% -u experiments\phase29_rules.py > %LOGS%\phase29-rules.out.log 2> %LOGS%\phase29-rules.err.log
echo %date% %time% phase 29 done >> %LOGS%\run_all.out.log

rem Phase 30, the test of the distance rule (src\symiv\selection2.py) on new samples. It runs the code of phase26.py
rem and of phase29_candidates.py, reads phase26\laws.json (its laws) and, for phase30-exploratory, the plain file
rem phase29\candidates.jsonl of the step above, so it comes after Phases 26 and 29. phase30-exploratory writes the
rem tables of the rule on the samples it was chosen on (phase30\exploratory.md; not evidence; a report without
rem samples if phase29\candidates.jsonl is missing). phase30-check draws the 792 samples and their fresh samples and
rem fails if two seeds coincide or if two samples, or one of them and a sample of Phases 26 and 27, share an array (it
rem writes phase30\draws_check.md). phase30-run makes 2,376 new searches on 792 samples and, for each sample, the
rem scoring and report of Phase 26, its analysis and the candidate record of Phase 29 (21.8 h of wall time with
rem 3 workers as logged in phase30\logs\run.log; 62.7 worker-hours summed over the run records); each front is saved
rem in phase30\search_cache as it ends, and a resumed run skips the samples that have a candidate record. The second
rem phase30-run does nothing when every sample is done; the job chain of the phase repeats the run in the same way.
rem phase30-analysis computes the selections, the verdicts and the seven expectations from candidates.jsonl
rem (summary.md, expectations.md). The two tables of the record (Section 7.2) are set by hand from those two files.
%PY% -u experiments\phase30.py --part exploratory > %LOGS%\phase30-exploratory.out.log 2> %LOGS%\phase30-exploratory.err.log
%PY% -u experiments\phase30.py --part check > %LOGS%\phase30-check.out.log 2> %LOGS%\phase30-check.err.log
%PY% -u experiments\phase30.py --part run --workers 3 >> %LOGS%\phase30-run.out.log 2>> %LOGS%\phase30-run.err.log
%PY% -u experiments\phase30.py --part run --workers 3 >> %LOGS%\phase30-run.out.log 2>> %LOGS%\phase30-run.err.log
%PY% -u experiments\phase30.py --part analysis > %LOGS%\phase30-analysis.out.log 2> %LOGS%\phase30-analysis.err.log
echo %date% %time% phase 30 done >> %LOGS%\run_all.out.log

rem Phase 31, the test of the distance rule (src\symiv\selection2.py, unchanged) on new samples of the
rem heteroskedastic cell, where the control-function condition of the first step fails. It runs the code of
rem phase30.py, and through it that of phase26.py and of phase29_candidates.py, reads phase26\laws.json (its
rem laws) and, for phase31-exploratory, the plain file phase29\candidates.jsonl, so it comes after Phases 26, 29
rem and 30. phase31-exploratory writes the tables of the rule on the 324 heteroskedastic samples of Phase 26, which
rem had been read (phase31\exploratory.md; not evidence). phase31-check draws the 216 samples and their fresh
rem samples and fails if two seeds coincide, if two samples, or one of them and a sample of Phases 26, 27 and 30,
rem share an array, or if the errors are not heteroskedastic as the cell says (it writes phase31\draws_check.md).
rem phase31-run makes 648 new searches on 216 samples and, for each sample, the scoring and report of Phase 26,
rem its analysis and the candidate record of Phase 29, by the loop of Phase 30 (8.7 h of wall time with 3 workers
rem as logged in phase31\logs\run.log; 25.4 worker-hours summed over the run records); each front is saved in
rem phase31\search_cache as it ends, and a resumed run skips the samples that have a candidate record. The second
rem phase31-run does nothing when every sample is done; the job chain of the phase repeats the run in the same way.
rem phase31-analysis computes the selections, the verdicts and the five expectations from candidates.jsonl
rem (summary.md, expectations.md). The table of the record (Section 7.3) is set by hand from expectations.md.
%PY% -u experiments\phase31.py --part exploratory > %LOGS%\phase31-exploratory.out.log 2> %LOGS%\phase31-exploratory.err.log
%PY% -u experiments\phase31.py --part check > %LOGS%\phase31-check.out.log 2> %LOGS%\phase31-check.err.log
%PY% -u experiments\phase31.py --part run --workers 3 >> %LOGS%\phase31-run.out.log 2>> %LOGS%\phase31-run.err.log
%PY% -u experiments\phase31.py --part run --workers 3 >> %LOGS%\phase31-run.out.log 2>> %LOGS%\phase31-run.err.log
%PY% -u experiments\phase31.py --part analysis > %LOGS%\phase31-analysis.out.log 2> %LOGS%\phase31-analysis.err.log
echo %date% %time% phase 31 done >> %LOGS%\run_all.out.log

rem Phase 32, the distance rule on the saved candidates of the Engel curves with two regressors (Phase 28), after
rem the fact. POST HOC: nothing in it was specified before the data were analysed, and it is a description, not a
rem test. No step runs a search. phase32-records reads phase28\runs.jsonl and analysis.jsonl and the ENIGH file
rem of Phase 28, refits the first step of each of the 24 runs from its recorded seed, computes the distance of
rem every saved candidate from it and writes the two selections, the verdict, the functionals and the hold-out
rem statistics to phase32\records.jsonl (95 s as summed over the records; a run with a record is skipped).
rem phase32-report writes phase32\summary.md from those records only.
%PY% -u experiments\phase32_enigh2_distance.py --part records >> %LOGS%\phase32-records.out.log 2>> %LOGS%\phase32-records.err.log
%PY% -u experiments\phase32_enigh2_distance.py --part report > %LOGS%\phase32-report.out.log 2> %LOGS%\phase32-report.err.log
echo %date% %time% phase 32 done >> %LOGS%\run_all.out.log

rem Phase 33, which estimate to report where the distance verdict is not positive. EXPLORATORY: nothing in it was
rem specified in advance, its samples are the used ones of Phases 26, 27, 30 and 31, and nothing it writes is
rem evidence. No step runs a search. It reads phase26\laws.json and the candidate records of Phases 29, 30 and 31
rem (phase29\candidates.jsonl or its gzip copy), so it comes after them. phase33-diag draws each of the 3,384
rem samples again from its seed, refits the first step and the sieve, checks them against the candidate record and
rem writes the diagnostics and the extended control functions to phase33\diag.jsonl (about 50 minutes with 2
rem workers); phase33-lm2 adds the statistic LM2 (phase33\lm2.jsonl; about 12 minutes); phase33-nonpar draws 756
rem exploratory samples of its own, first step only (phase33\nonpar.jsonl; not timed). The three skip the samples
rem that have a record. phase33-rules, which must come last, chooses the constants of 21 rules on the samples of
rem even seed index, scores them on the odd ones and writes every rule tried to phase33\exploratory.md (not timed).
%PY% -u experiments\phase33_explore.py --part diag --workers 2 >> %LOGS%\phase33-diag.out.log 2>> %LOGS%\phase33-diag.err.log
%PY% -u experiments\phase33_explore.py --part lm2 --workers 2 >> %LOGS%\phase33-lm2.out.log 2>> %LOGS%\phase33-lm2.err.log
%PY% -u experiments\phase33_explore.py --part nonpar --workers 2 >> %LOGS%\phase33-nonpar.out.log 2>> %LOGS%\phase33-nonpar.err.log
%PY% -u experiments\phase33_explore.py --part rules > %LOGS%\phase33-rules.out.log 2> %LOGS%\phase33-rules.err.log
echo %date% %time% phase 33 done >> %LOGS%\run_all.out.log

rem Phase 34, the test on new samples of the extended control function reported behind the test LM2 (the rule R3 of
rem src\symiv\extcf.py, which the exploration of Phase 33 led to). Its specification is the docstring of
rem phase34.py, which imports phase31.py (and through it phase30.py, phase26.py, phase27.py and
rem phase29_candidates.py) and phase33_explore.py; it reads phase26\laws.json and, for phase34-exploratory, the
rem candidate records of Phases 29, 30 and 31 and phase33\diag.jsonl and lm2.jsonl, so it comes after Phase 33.
rem phase34-exploratory draws 810 exploratory samples (first step only) and writes the expectation functions on
rem them and on the used candidate records (phase34\exploratory.md, exploratory_N.jsonl; not evidence).
rem phase34-check draws the 4,536 samples and fresh samples of the design and fails if two share an array, if one
rem shares an array with a sample of Phases 26, 27, 30 or 31 or with an exploratory draw of Phases 33 and 34, or if
rem the error of a form is not what the form says (it writes phase34\draws_check.md; about 57 s). phase34-runN is
rem Part N: 3,240 first-step samples under five forms of the error, no formula and no search (488 s with 3 workers;
rem a sample with a record is skipped). phase34-run is Part F: 1,944 new searches on 648 samples in three cells and,
rem for each sample, the scoring and report of Phase 26, its analysis, the candidate record of Phase 29 and its
rem extension with LM2 and the extended control function, in one worker (25.0 h of wall time in one pass with 3
rem workers as logged in phase34\logs\run.log; 72.5 worker-hours summed over the run records); each front is
rem saved in phase34\search_cache as it ends, and a resumed run skips the samples that have a candidate record.
rem The second phase34-run does nothing when every sample is done; the job chain of the phase repeats the run in
rem the same way. phase34-analysis computes the reported estimates and the thirteen expectations from partN.jsonl
rem and candidates.jsonl (summary.md, expectations.md). The table of the record (Section 7.4) is set by hand from
rem expectations.md.
%PY% -u experiments\phase34.py --part exploratory > %LOGS%\phase34-exploratory.out.log 2> %LOGS%\phase34-exploratory.err.log
%PY% -u experiments\phase34.py --part check > %LOGS%\phase34-check.out.log 2> %LOGS%\phase34-check.err.log
%PY% -u experiments\phase34.py --part runN --workers 3 >> %LOGS%\phase34-runN.out.log 2>> %LOGS%\phase34-runN.err.log
%PY% -u experiments\phase34.py --part run --workers 3 >> %LOGS%\phase34-run.out.log 2>> %LOGS%\phase34-run.err.log
%PY% -u experiments\phase34.py --part run --workers 3 >> %LOGS%\phase34-run.out.log 2>> %LOGS%\phase34-run.err.log
%PY% -u experiments\phase34.py --part analysis > %LOGS%\phase34-analysis.out.log 2> %LOGS%\phase34-analysis.err.log
echo %date% %time% phase 34 done >> %LOGS%\run_all.out.log

rem Phase 35, the extended first step of Phase 34 on the Engel curves with two regressors (Phase 28), after the
rem fact and in an adapted form. POST HOC: nothing in it was specified before the data were analysed, and it is a
rem description, not a test. No step runs a search and none needs Julia. It reads the ENIGH file of Phase 28,
rem phase28\runs.jsonl and phase32\records.jsonl, so it comes after Phases 28 and 32; it imports
rem phase32_enigh2_distance.py (and through it phase28_enigh2.py and phase25_common.py), phase29_candidates.py,
rem src\symiv\extcf.py and selection2.py, and its toy design the generator of tests\test_multi_exog.py.
rem phase35-check writes, for each of the 24 runs, whether the rule of Phase 34 can be applied as it is (it cannot:
rem household size is exogenous and its first-stage residual is rounding noise) and no value of the test
rem (phase35\check.jsonl; not timed). phase35-null is the calibration of the adapted test where the
rem control-function condition holds: 1,200 draws on the regressors, instruments and sampling units of the
rem application, with outcomes generated from the first-step fit of each run (phase35\null.jsonl and null.md,
rem which states the rule by which the application is read; 3,010 s summed over the draws, about 25 minutes with 2
rem workers; the wall time was not recorded). phase35-toy runs 320 samples of a toy design in which the condition
rem holds exactly and writes null.md again (phase35\toy.jsonl; not timed). phase35-records applies the adapted
rem test and estimate to the 24 runs (phase35\records.jsonl; 52 s as summed over the records); the script
rem refuses this part without --adapted. The four skip what has a record. phase35-report, which comes after
rem phase35-null because it reads the rate of rejections of the calibration, writes phase35\summary.md. In the
rem committed history the first three steps and their records were committed before the fourth was run; a rerun
rem cannot reproduce that order. The paragraphs of the record (Sections 7.4 to 7.6) are set by hand from summary.md
rem and null.md.
%PY% -u experiments\phase35_enigh2_extcf.py --part check >> %LOGS%\phase35-check.out.log 2>> %LOGS%\phase35-check.err.log
%PY% -u experiments\phase35_enigh2_extcf.py --part null --workers 2 >> %LOGS%\phase35-null.out.log 2>> %LOGS%\phase35-null.err.log
%PY% -u experiments\phase35_enigh2_extcf.py --part toy >> %LOGS%\phase35-toy.out.log 2>> %LOGS%\phase35-toy.err.log
%PY% -u experiments\phase35_enigh2_extcf.py --part records --adapted >> %LOGS%\phase35-records.out.log 2>> %LOGS%\phase35-records.err.log
%PY% -u experiments\phase35_enigh2_extcf.py --part report > %LOGS%\phase35-report.out.log 2> %LOGS%\phase35-report.err.log
echo %date% %time% phase 35 done >> %LOGS%\run_all.out.log

rem Phase 36, explorations on used samples: the strength of the instruments in conventional units, rules that try the
rem listed forms before the searches, and intervals for an elasticity after the selection of a form. EXPLORATORY: every
rem sample of the evaluations used here had been read before, nothing was specified in advance and nothing these steps
rem write is evidence. No step runs a search and none needs Julia. They read the candidate records of Phases 29, 30, 31
rem and 34, the analysis records of Phases 26, 27, 30, 31 and 34, the diagnostics of Phase 33 and, for phase36-onereg,
rem arms.jsonl and analysis.jsonl of Phases 17, 18 and 24, so they come after all of those; phase36-enigh reads the
rem ENIGH file of Phase 28. The records are in the subfolders listfirst, strength and inference of experiments\phase36:
rem clear_results.py does not see them and they have no checksum, so move them aside by hand to start from scratch.
rem phase36-strength-run draws the 4,032 samples again from their seeds and computes their first-stage statistics
rem (not timed); phase36-enigh does it for the application; phase36-strength-report writes strength.md and cells.jsonl,
rem and phase36-strength-table the record supplement's Table S101 (paper\tables\supp_strength.tex). phase36-load reads the
rem candidate records into listfirst\cache.pkl, a derived file that git ignores and that has to be deleted when those
rem records change; phase36-pairs compares the formulas of the pooled and of the listed selection (77 s);
rem phase36-onereg applies the distance rule to the saved candidates of Phases 17, 18 and 24 (1,402 s); phase36-tables
rem writes rules.jsonl and exploratory.md (213 s). phase36-verify checks the standard errors of the intervals on 200
rem new draws of each of five configurations (127 s; the script's own default is 300); phase36-inference-run selects a
rem form on one half of each of 168 samples and estimates it on the other (7,450 s with 2 workers) and reads the plain
rem file phase29\candidates.jsonl of phase29-records; phase36-pseudo computes where the wrong forms converge (172 s),
rem phase36-boot a bootstrap of the spline on nine samples (296 s), phase36-flags checks the true-form flags again, and
rem phase36-inference-report writes results.md. The record's Table 2, the arms of Phase 26, is written with the tables of
rem Phases 26 and 27 above. The steps that write one line per sample skip what has a record.
%PY% -u experiments\phase36_strength.py --part run >> %LOGS%\phase36-strength-run.out.log 2>> %LOGS%\phase36-strength-run.err.log
%PY% -u experiments\phase36_strength.py --part enigh >> %LOGS%\phase36-enigh.out.log 2>> %LOGS%\phase36-enigh.err.log
%PY% -u experiments\phase36_strength.py --part report > %LOGS%\phase36-strength-report.out.log 2> %LOGS%\phase36-strength-report.err.log
%PY% -u experiments\phase36_strength_table.py > %LOGS%\phase36-strength-table.out.log 2> %LOGS%\phase36-strength-table.err.log
%PY% -u experiments\phase36_listfirst.py --part load > %LOGS%\phase36-load.out.log 2> %LOGS%\phase36-load.err.log
%PY% -u experiments\phase36_listfirst.py --part pairs >> %LOGS%\phase36-pairs.out.log 2>> %LOGS%\phase36-pairs.err.log
%PY% -u experiments\phase36_listfirst.py --part onereg >> %LOGS%\phase36-onereg.out.log 2>> %LOGS%\phase36-onereg.err.log
%PY% -u experiments\phase36_listfirst.py --part tables > %LOGS%\phase36-tables.out.log 2> %LOGS%\phase36-tables.err.log
%PY% -u experiments\phase36_inference.py --part verify --reps 200 >> %LOGS%\phase36-verify.out.log 2>> %LOGS%\phase36-verify.err.log
%PY% -u experiments\phase36_inference.py --part run --workers 2 --blocks 5 >> %LOGS%\phase36-inference-run.out.log 2>> %LOGS%\phase36-inference-run.err.log
%PY% -u experiments\phase36_inference.py --part pseudo >> %LOGS%\phase36-pseudo.out.log 2>> %LOGS%\phase36-pseudo.err.log
%PY% -u experiments\phase36_inference.py --part boot >> %LOGS%\phase36-boot.out.log 2>> %LOGS%\phase36-boot.err.log
%PY% -u experiments\phase36_inference.py --part flags >> %LOGS%\phase36-flags.out.log 2>> %LOGS%\phase36-flags.err.log
%PY% -u experiments\phase36_inference.py --part report > %LOGS%\phase36-inference-report.out.log 2> %LOGS%\phase36-inference-report.err.log
rem The one procedure (README 12.33), in this order: every candidate fitted with the control function (5.8 worker-hours), two
rem tests of the selected formula, the procedure on 864 used samples, bootstrap intervals on 456 (4.2 worker-hours), and, post
rem hoc, the Engel curves of Phase 28. No search; the fronts are those saved by the earlier phases. Also post hoc, after
rem the size step: phase36-enigh-distance the distances of the formulas from the spline and the constants of food away from
rem home, phase36-enigh-constants-boot their 100 resamples (neither timed), phase36-enigh-check the check of the
rem control-function condition with a test of the moments alone (148 s), and phase36-enigh-weights the first step fitted
rem with the survey weights and a bootstrap of the sampling units (497 s; the committed run used --boot 99, the script's
rem default is 199); these four overwrite their records. Then phase36-enigh-table writes paper\tables\app_main.tex and
rem supp_app.tex, which the paper no longer prints.
%PY% -u experiments\phase36_pcf.py --part run --workers 2 --max-priority 3 >> %LOGS%\phase36-pcf-run.out.log 2>> %LOGS%\phase36-pcf-run.err.log
%PY% -u experiments\phase36_pcf.py --part report > %LOGS%\phase36-pcf-report.out.log 2> %LOGS%\phase36-pcf-report.err.log
%PY% -u experiments\phase36_pcf_lf.py --part run --workers 2 >> %LOGS%\phase36-lf-run.out.log 2>> %LOGS%\phase36-lf-run.err.log
%PY% -u experiments\phase36_pcf_lf.py --part report > %LOGS%\phase36-lf-report.out.log 2> %LOGS%\phase36-lf-report.err.log
%PY% -u experiments\phase36_pcf_lfg.py --part run --workers 2 >> %LOGS%\phase36-lfg-run.out.log 2>> %LOGS%\phase36-lfg-run.err.log
%PY% -u experiments\phase36_pcf_lfg.py --part size > %LOGS%\phase36-lfg-size.out.log 2> %LOGS%\phase36-lfg-size.err.log
%PY% -u experiments\phase36_formula.py --part run --workers 2 --indices 4 >> %LOGS%\phase36-formula-run.out.log 2>> %LOGS%\phase36-formula-run.err.log
%PY% -u experiments\phase36_formula.py --part report > %LOGS%\phase36-formula-report.out.log 2> %LOGS%\phase36-formula-report.err.log
%PY% -u experiments\phase36_pcf_boot.py --part run --workers 2 --indices 4 >> %LOGS%\phase36-pcf-boot-run.out.log 2>> %LOGS%\phase36-pcf-boot-run.err.log
%PY% -u experiments\phase36_pcf_boot.py --part report > %LOGS%\phase36-pcf-boot-report.out.log 2> %LOGS%\phase36-pcf-boot-report.err.log
%PY% -u experiments\phase36_enigh_formula.py --part run --workers 1 >> %LOGS%\phase36-enigh-formula-run.out.log 2>> %LOGS%\phase36-enigh-formula-run.err.log
%PY% -u experiments\phase36_enigh_formula.py --part report > %LOGS%\phase36-enigh-formula-report.out.log 2> %LOGS%\phase36-enigh-formula-report.err.log
%PY% -u experiments\phase36_enigh_boot.py --part run >> %LOGS%\phase36-enigh-boot-run.out.log 2>> %LOGS%\phase36-enigh-boot-run.err.log
%PY% -u experiments\phase36_enigh_boot.py --part report > %LOGS%\phase36-enigh-boot-report.out.log 2> %LOGS%\phase36-enigh-boot-report.err.log
%PY% -u experiments\phase36_enigh_size.py --part run >> %LOGS%\phase36-enigh-size-run.out.log 2>> %LOGS%\phase36-enigh-size-run.err.log
%PY% -u experiments\phase36_enigh_size.py --part report > %LOGS%\phase36-enigh-size-report.out.log 2> %LOGS%\phase36-enigh-size-report.err.log
%PY% -u experiments\phase36_enigh_distance.py > %LOGS%\phase36-enigh-distance.out.log 2> %LOGS%\phase36-enigh-distance.err.log
%PY% -u experiments\phase36_enigh_distance.py --part boot > %LOGS%\phase36-enigh-constants-boot.out.log 2> %LOGS%\phase36-enigh-constants-boot.err.log
%PY% -u experiments\phase36_enigh_check.py > %LOGS%\phase36-enigh-check.out.log 2> %LOGS%\phase36-enigh-check.err.log
%PY% -u experiments\phase36_enigh_weights.py --boot 99 > %LOGS%\phase36-enigh-weights.out.log 2> %LOGS%\phase36-enigh-weights.err.log
%PY% -u experiments\phase36_enigh_table.py > %LOGS%\phase36-enigh-table.out.log 2> %LOGS%\phase36-enigh-table.err.log
echo %date% %time% phase 36 done >> %LOGS%\run_all.out.log

rem Phase 37, the evaluation of the one procedure (README 12.34) on 54 new laws and six designs, 972 samples, specified
rem before any of them was drawn (commit d68748e). It runs three searches a sample, so it needs Julia. The laws are the
rem committed files experiments\phase37\laws*.json: the program that drew them (phase37_laws.py) refuses to overwrite them,
rem so it is not a step here, and clear_results.py lists them with the results, so they are restored from git when
rem laws.json is missing. The run skips the samples that have a record; clear_results.py removes experiments\phase37\*.jsonl
rem but not search_cache\, which has to be moved aside for the searches to be made again (otherwise the run reads the saved
rem fronts: REPLICATION.md, section 5.5). One sample (d = 1, law a4, design hfs, seed index 2) fails in every pass, its
rem outcome being infinite (REPLICATION.md, section 5.4, step 31), so phase37-run ends with an error in its log and the
rem analysis scores the other 971; run the chain again only if other samples are missing. phase37_tables.py refuses an
rem incomplete run: phase37-laws-table writes the tables of the laws (supp_new_laws.tex), phase37-tables
rem the tables of the supplement from the 971 samples (new_*.tex, supp_new_bylaw.tex), phase37-figures its two figures, and
rem phase37-posthoc the analysis after the fact (posthoc.md; supp_new_posthoc.tex, no longer printed). None of these four was timed. Also post
rem hoc, phase37-snr the results by the signal-to-noise ratio of the law (snr.md, supp_snr.tex; about 10 s). Development,
rem post hoc: phase37-checkn draws one new sample of n = 32,000 per law with one or two regressors and per design (72) and
rem applies the check of the control-function condition and Hansen's J of the sieve (232 s, no search). It skips the samples
rem that have a record in experiments\phase37\cfdev\checkn.jsonl, which clear_results.py does not see: move that folder
rem aside by hand to start from scratch. The development on the 971 samples (phase37_cfdev.py, then phase37_splinej.py;
rem 12.4 worker-hours with 3 workers, then 534 s; no search) is not a step of this chain: it was computed after the
rem results had been read, by the jobs of REPLICATION.md, section 5.4, step 31. Its records are committed in the same
rem folder; where they are present, phase37-cfdev-tables writes supp_cfdev_*.tex (no longer printed in the supplement) from them (about
rem 11 s), and otherwise the step is skipped and the committed tables are kept. After a rerun of the searches, run the
rem development again first, or move the folder aside.
if not exist experiments\phase37\laws.json git checkout -- experiments/phase37/laws.json experiments/phase37/laws_d1.json experiments/phase37/laws_d2.json experiments/phase37/laws_d3.json
%PY% -u experiments\phase37.py --part count > %LOGS%\phase37-count.out.log 2> %LOGS%\phase37-count.err.log
%PY% -u experiments\phase37.py --part check > %LOGS%\phase37-check.out.log 2> %LOGS%\phase37-check.err.log
%PY% -u experiments\phase37.py --part run --workers 3 >> %LOGS%\phase37-run.out.log 2>> %LOGS%\phase37-run.err.log
%PY% -u experiments\phase37.py --part analysis > %LOGS%\phase37-analysis.out.log 2> %LOGS%\phase37-analysis.err.log
%PY% -u experiments\phase37_tables.py --laws > %LOGS%\phase37-laws-table.out.log 2> %LOGS%\phase37-laws-table.err.log
%PY% -u experiments\phase37_tables_971.py > %LOGS%\phase37-tables.out.log 2> %LOGS%\phase37-tables.err.log
%PY% -u experiments\phase37_figures.py > %LOGS%\phase37-figures.out.log 2> %LOGS%\phase37-figures.err.log
%PY% -u experiments\phase37_posthoc.py > %LOGS%\phase37-posthoc.out.log 2> %LOGS%\phase37-posthoc.err.log
%PY% -u experiments\phase37_snr.py > %LOGS%\phase37-snr.out.log 2> %LOGS%\phase37-snr.err.log
%PY% -u experiments\phase37_checkn.py >> %LOGS%\phase37-checkn.out.log 2>> %LOGS%\phase37-checkn.err.log
set CFDEV=0
if exist experiments\phase37\cfdev\records.jsonl if exist experiments\phase37\cfdev\splinej.jsonl set CFDEV=1
if %CFDEV%==1 %PY% -u experiments\phase37_cfdev_tables.py > %LOGS%\phase37-cfdev-tables.out.log 2> %LOGS%\phase37-cfdev-tables.err.log
if %CFDEV%==0 echo %date% %time% phase37-cfdev-tables skipped: no development records in experiments\phase37\cfdev >> %LOGS%\run_all.out.log
echo %date% %time% phase 37 done >> %LOGS%\run_all.out.log

rem Phase 38, the procedure with a check of its condition (README, section 11) on 72 new laws and seven designs, 792
rem samples, specified before any of them was drawn (commit aa290ce). It runs searches on every sample, so it needs
rem Julia. The laws are the committed files experiments\phase38\laws*.json: the program that drew them
rem (phase38_laws.py) refuses to overwrite them, so it is not a step here, and clear_results.py lists them with the
rem results, so they are restored from git when laws.json is missing. The run skips the samples whose records are all
rem on disk and reuses the saved searches of a sample that was interrupted; clear_results.py removes
rem experiments\phase38\*.jsonl but not search_cache\, which has to be moved aside for the searches to be made
rem again. The committed run took 47.7 hours of wall time with 3 workers on a 4-core laptop, about 12.3 of them in
rem hibernation or standby (126.5 worker-hours summed over its records; REPLICATION.md, section 3.3). One sample
rem (d = 2, law a4, design hfs5, seed index 0) fails in every pass, in the step of the spline's intervals of its
rem further computations (extras.jsonl; REPLICATION.md, section 5.4, step 32), so phase38-run tries it twice and ends with an
rem error code, which this script does not test, and the analysis scores the other 791; run the chain again only if
rem other samples are missing. phase38-tables, written after the results had been read, writes the tables of the
rem paper from the samples that have all their records (second_*.tex and supp_second_*.tex, in the
rem supplement; not timed).
if not exist experiments\phase38\laws.json git checkout -- experiments/phase38/laws.json experiments/phase38/laws_d1.json experiments/phase38/laws_d2.json experiments/phase38/laws_d3.json
%PY% -u experiments\phase38.py --part count > %LOGS%\phase38-count.out.log 2> %LOGS%\phase38-count.err.log
%PY% -u experiments\phase38.py --part check > %LOGS%\phase38-check.out.log 2> %LOGS%\phase38-check.err.log
%PY% -u experiments\phase38.py --part run --workers 3 >> %LOGS%\phase38-run.out.log 2>> %LOGS%\phase38-run.err.log
%PY% -u experiments\phase38.py --part analysis > %LOGS%\phase38-analysis.out.log 2> %LOGS%\phase38-analysis.err.log
%PY% -u experiments\phase38_tables.py > %LOGS%\phase38-tables.out.log 2> %LOGS%\phase38-tables.err.log
echo %date% %time% phase 38 done >> %LOGS%\run_all.out.log

rem Phase 39, the procedure with the check on three public samples of household budgets (README, section 11),
rem specified before any model was fitted on them (commit a9d7ea9). It runs searches, so it needs Julia. Its data are
rem not in the repository and fetch_data.py does not download them: REPLICATION.md, section 2, says which files to
rem put in data\candidates\engel95_bck2007, engel_bdp1998 and engel_shiw_bn2015. Where one of the three files is
rem missing the steps are skipped. The run skips the units that have a record, and reads the fronts of the searches
rem from experiments\phase39\search_cache where they are, so that with the committed fronts in place it repeats
rem everything but the searches; move that folder aside for the searches to be made again (they are not reproducible
rem from their seeds). The committed run took 66 minutes with 3 workers for its 36 units, with no error, and six of
rem its seven expectations hold (README, section 12.36). Its records are written to experiments\phase39\.
rem phase39-tables, written after the results had been read, writes the tables of the paper from the 36 records
rem (engel_*.tex and supp_engel_*.tex, of which the supplement prints engel_main, engel_expectations and supp_engel_halves; not timed).
set P39=0
if exist data\candidates\engel95_bck2007\engel95.csv if exist data\candidates\engel_bdp1998\bdp-data.asc if exist data\candidates\engel_shiw_bn2015\bn-data.csv set P39=1
if %P39%==1 %PY% -u experiments\phase39.py --part count > %LOGS%\phase39-count.out.log 2> %LOGS%\phase39-count.err.log
if %P39%==1 %PY% -u experiments\phase39.py --part run --workers 3 >> %LOGS%\phase39-run.out.log 2>> %LOGS%\phase39-run.err.log
if %P39%==1 %PY% -u experiments\phase39.py --part analysis > %LOGS%\phase39-analysis.out.log 2> %LOGS%\phase39-analysis.err.log
if %P39%==1 %PY% -u experiments\phase39_tables.py > %LOGS%\phase39-tables.out.log 2> %LOGS%\phase39-tables.err.log
if %P39%==0 echo %date% %time% phase 39 skipped: its data files are not in data\candidates >> %LOGS%\run_all.out.log
echo %date% %time% phase 39 done >> %LOGS%\run_all.out.log

rem Phase 40, after the results of Phases 37 and 38 had been read (README, sections 12.37 and 12.38). The development
rem comparison (post hoc; not evidence) draws the samples of the two phases again, reads their saved fronts and refits
rem every variant of what could be reported, with the rivals and the intervals: 18.1 worker-hours with 2 workers in the
rem committed run. The study of the two tests and the check at fixed forms was specified before it was run (commit
rem ab7031f): 238 cells, 160,400 replications, 11.1 hours of one process. Neither makes a search. Both skip what has
rem a record. The tables scripts write the tables dev_*.tex, size_*.tex and region_main.tex of paper\tables;
rem phase39-shape and phase37-figures-se are post hoc diagnostics from records.
%PY% -u experiments\phase40_dev.py --design 37 --part run --workers 2 >> %LOGS%\phase40-dev37.out.log 2>> %LOGS%\phase40-dev37.err.log
%PY% -u experiments\phase40_dev.py --design 38 --part run --workers 2 >> %LOGS%\phase40-dev38.out.log 2>> %LOGS%\phase40-dev38.err.log
%PY% -u experiments\phase40_dev.py --design 37 --part pooled --workers 2 >> %LOGS%\phase40-pooled.out.log 2>> %LOGS%\phase40-pooled.err.log
%PY% -u experiments\phase40_dev.py --part report > %LOGS%\phase40-dev-report.out.log 2> %LOGS%\phase40-dev-report.err.log
%PY% -u experiments\phase40_size.py --part count > %LOGS%\phase40-size-count.out.log 2> %LOGS%\phase40-size-count.err.log
%PY% -u experiments\phase40_size.py --part run >> %LOGS%\phase40-size-run.out.log 2>> %LOGS%\phase40-size-run.err.log
%PY% -u experiments\phase40_size.py --part report > %LOGS%\phase40-size-report.out.log 2> %LOGS%\phase40-size-report.err.log
%PY% -u experiments\phase40_tables.py > %LOGS%\phase40-tables.out.log 2> %LOGS%\phase40-tables.err.log
%PY% -u experiments\phase40_size_tables.py > %LOGS%\phase40-size-tables.out.log 2> %LOGS%\phase40-size-tables.err.log
%PY% -u experiments\phase40_region_tables.py > %LOGS%\phase40-region-tables.out.log 2> %LOGS%\phase40-region-tables.err.log
%PY% -u experiments\phase40_region_se.py > %LOGS%\phase40-region-se.out.log 2> %LOGS%\phase40-region-se.err.log
%PY% -u experiments\phase39_shape.py > %LOGS%\phase39-shape.out.log 2> %LOGS%\phase39-shape.err.log
%PY% -u experiments\phase37_figures_se.py > %LOGS%\phase37-figures-se.out.log 2> %LOGS%\phase37-figures-se.err.log
echo %date% %time% phase 40 done >> %LOGS%\run_all.out.log

rem Phase 41, the Monte Carlo study calibrated to the three household samples of Phase 39 and the application again
rem (README, section 12.39), specified before any replication of its design was run (commit d66de54). It needs the
rem three data files of Phase 39 and, for the searches, Julia; where a file is missing the steps are skipped. The
rem committed run took 38 minutes for the 15 units of the application and 25.4 hours for the 9,600 replications, with
rem 3 workers; none failed. The run skips what has a record. The records of the Monte Carlo are committed compressed
rem (experiments/phase41/mc.jsonl.gz): where the plain file is absent and the compressed one is there, the first step
rem restores it, so that with the committed records in place nothing is run again; clear_results.py removes both.
rem The fronts of the searches of the application are read from experiments/phase41/app_cache where they are.
rem phase41-expect scores the 18 expectations; phase41-shape (not part of the specification) fits the units of the
rem application again from the saved fronts; phase41-tables, written after the results had been read, writes the
rem tables calib_*.tex and engel2_*.tex of paper\tables.
if %P39%==1 if not exist experiments\phase41\mc.jsonl if exist experiments\phase41\mc.jsonl.gz %PY% -c "import gzip,shutil; shutil.copyfileobj(gzip.open('experiments/phase41/mc.jsonl.gz','rb'), open('experiments/phase41/mc.jsonl','wb'))" > %LOGS%\phase41-restore.out.log 2> %LOGS%\phase41-restore.err.log
if %P39%==1 %PY% -u experiments\phase41.py --part count > %LOGS%\phase41-count.out.log 2> %LOGS%\phase41-count.err.log
if %P39%==1 %PY% -u experiments\phase41.py --part app --workers 3 >> %LOGS%\phase41-app.out.log 2>> %LOGS%\phase41-app.err.log
if %P39%==1 %PY% -u experiments\phase41.py --part run --workers 3 >> %LOGS%\phase41-run.out.log 2>> %LOGS%\phase41-run.err.log
if %P39%==1 %PY% -u experiments\phase41.py --part report > %LOGS%\phase41-report.out.log 2> %LOGS%\phase41-report.err.log
if %P39%==1 %PY% -u experiments\phase41_expect.py > %LOGS%\phase41-expect.out.log 2> %LOGS%\phase41-expect.err.log
if %P39%==1 %PY% -u experiments\phase41_shape.py --workers 3 > %LOGS%\phase41-shape.out.log 2> %LOGS%\phase41-shape.err.log
if %P39%==1 %PY% -u experiments\phase41_tables.py > %LOGS%\phase41-tables.out.log 2> %LOGS%\phase41-tables.err.log
if %P39%==0 echo %date% %time% phase 41 skipped: its data files are not in data\candidates >> %LOGS%\run_all.out.log
echo %date% %time% phase 41 done >> %LOGS%\run_all.out.log

rem Phase 42, the Monte Carlo study with two regressors calibrated to the household survey of Phase 28 and the
rem applications with more resamples (README, section 12.40), specified before any replication of its design was run
rem (commit 3c68a7f). It needs data\enigh2022.csv (fetched above), the three data files of Phase 39, the fronts of the
rem application of Phase 41 (experiments\phase41\app_cache) and, for the searches, Julia; where a file is missing the
rem steps are skipped. The committed run took 41.5 hours of wall time for the 4,020 units of the Monte Carlo and 6.2 for
rem the 11 units of the applications, with 3 workers (the wall time includes pauses of the machine; the records sum to
rem 124.5 and 11.5 worker-hours); none failed in the Monte Carlo. Every part skips what has a record. phase42-app runs
rem the food share of the survey and the three Engel samples and ends with an error on the seven other shares (an error
rem of the code of the specification, which is kept as committed: a KeyError on the calibration file); phase42-shares
rem runs those seven with the same app_task (experiments\phase42_shares.py, committed before any result was read).
rem phase42-expect scores the 18 and 5 expectations; phase42-tables, written after the results had been read, writes
rem the tables of the paper (paper\tables\multi_*.tex) and experiments\phase42\facts.md.
set P42=0
if %P39%==1 if exist data\enigh2022.csv set P42=1
if %P42%==1 %PY% -u experiments\phase42.py --part count > %LOGS%\phase42-count.out.log 2> %LOGS%\phase42-count.err.log
if %P42%==1 %PY% -u experiments\phase42.py --part run --workers 3 >> %LOGS%\phase42-run.out.log 2>> %LOGS%\phase42-run.err.log
if %P42%==1 %PY% -u experiments\phase42.py --part app --workers 3 >> %LOGS%\phase42-app.out.log 2>> %LOGS%\phase42-app.err.log
if %P42%==1 %PY% -u experiments\phase42_shares.py --check > %LOGS%\phase42-shares-check.out.log 2> %LOGS%\phase42-shares-check.err.log
if %P42%==1 %PY% -u experiments\phase42_shares.py --workers 3 >> %LOGS%\phase42-shares.out.log 2>> %LOGS%\phase42-shares.err.log
if %P42%==1 %PY% -u experiments\phase42.py --part report > %LOGS%\phase42-report.out.log 2> %LOGS%\phase42-report.err.log
if %P42%==1 %PY% -u experiments\phase42_expect.py > %LOGS%\phase42-expect.out.log 2> %LOGS%\phase42-expect.err.log
if %P42%==1 %PY% -u experiments\phase42_tables.py > %LOGS%\phase42-tables.out.log 2> %LOGS%\phase42-tables.err.log
if %P42%==0 echo %date% %time% phase 42 skipped: data\enigh2022.csv or the data files of Phase 39 are missing >> %LOGS%\run_all.out.log
echo %date% %time% phase 42 done >> %LOGS%\run_all.out.log

rem Phase 44, the study of the procedure with its searches in every replication against rivals that choose a
rem polynomial's degree by AIC and by cross-validation, averages over degrees, a choice among the templates and
rem ablations without the tests, on truths away from the additive form and on samples drawn from the survey, specified
rem before any replication of its design was run (commit 48f9c12). It needs what Phase 42 needs, the records of the
rem applications of Phase 42 (experiments\phase42\app.jsonl) and experiments\phase44\calibration.json (committed with
rem the specification); where one is missing the steps are skipped. 52 cells and 17,411 units; the committed run took
rem 71.9 hours with 3 workers (215 worker-hours). The records of its Monte Carlo are committed compressed
rem (experiments\phase44\mc.jsonl.gz, the plain file is above the size limit of the host): where the plain file is
rem absent and the compressed one is there, the first step restores it, so that with the committed records in place
rem nothing is run again; clear_results.py removes both. Every part skips what has a record, but for the 11 units of the applications, its last block: if
rem the run is started again during or after that block they are computed again and written a second time (the same
rem numbers, the seeds are fixed; phase44_tables.py keeps the last). phase44-expect scores the expectations H1 to H13;
rem phase44-tables writes paper\tables\p44_*.tex, three figures and experiments\phase44\facts.md, with --partial
rem because it otherwise reads the records only after the job chain has written experiments\phase44\logs\chain_done.txt;
rem phase44-main-tables cuts the compact tables of the main text, paper\tables\p44_main_*.tex, from those tables and
rem reads no record.
set P44=0
if %P42%==1 if exist experiments\phase42\app.jsonl if exist experiments\phase44\calibration.json set P44=1
if %P44%==1 if not exist experiments\phase44\mc.jsonl if exist experiments\phase44\mc.jsonl.gz %PY% -c "import gzip,shutil; shutil.copyfileobj(gzip.open('experiments/phase44/mc.jsonl.gz','rb'), open('experiments/phase44/mc.jsonl','wb'))" > %LOGS%\phase44-restore.out.log 2> %LOGS%\phase44-restore.err.log
if %P44%==1 %PY% -u experiments\phase44.py --part count > %LOGS%\phase44-count.out.log 2> %LOGS%\phase44-count.err.log
if %P44%==1 %PY% -u experiments\phase44.py --part run --workers 3 >> %LOGS%\phase44-run.out.log 2>> %LOGS%\phase44-run.err.log
if %P44%==1 %PY% -u experiments\phase44.py --part report > %LOGS%\phase44-report.out.log 2> %LOGS%\phase44-report.err.log
if %P44%==1 %PY% -u experiments\phase44_expect.py > %LOGS%\phase44-expect.out.log 2> %LOGS%\phase44-expect.err.log
if %P44%==1 %PY% -u experiments\phase44_tables.py --partial > %LOGS%\phase44-tables.out.log 2> %LOGS%\phase44-tables.err.log
if %P44%==1 %PY% -u experiments\phase44_main_tables.py > %LOGS%\phase44-main-tables.out.log 2> %LOGS%\phase44-main-tables.err.log
if %P44%==0 echo %date% %time% phase 44 skipped: a data file, the records of the applications of Phase 42 or the calibration of Phase 44 is missing >> %LOGS%\run_all.out.log
echo %date% %time% phase 44 done >> %LOGS%\run_all.out.log

rem Phase 45, an application specified before any wave other than 2022 was read (commit e44d92c): the bias of the
rem consumer price index read from the drift of the food Engel curve, Mexico 2016 to 2024, with the linear form tested
rem and replaced by the procedure. fetch_waves downloads the household summary tables of the waves of 2016, 2018, 2020
rem and 2024 of the survey and the consumer price indices of the cities from INEGI (public files, no account; it
rem skips what is there) and writes data\inpc_state_wave.csv; it needs data\enigh2022.csv, which fetch_data.py
rem writes. Where a file is missing after it the steps are skipped. Nine units (five waves pooled without and with
rem the searches, the pooled sample without 2020, a placebo on the 2022 wave, and each wave alone); a unit resumes from
rem its checkpoint of resamples (experiments\phase45\ckpt). phase45-expect scores the decision rule and the
rem expectations X1 to X3; phase45-tables writes the tables of the paper from the records.
set P45=0
if exist data\enigh2022.csv %PY% -u experiments\fetch_waves.py >> %LOGS%\phase45-fetch.out.log 2>> %LOGS%\phase45-fetch.err.log
if exist data\enigh2016.csv if exist data\enigh2018.csv if exist data\enigh2020.csv if exist data\enigh2022.csv if exist data\enigh2024.csv if exist data\inpc_state_wave.csv set P45=1
if %P45%==1 %PY% -u experiments\phase45.py --part count > %LOGS%\phase45-count.out.log 2> %LOGS%\phase45-count.err.log
if %P45%==1 %PY% -u experiments\phase45.py --part run --workers 3 >> %LOGS%\phase45-run.out.log 2>> %LOGS%\phase45-run.err.log
if %P45%==1 %PY% -u experiments\phase45.py --part report > %LOGS%\phase45-report.out.log 2> %LOGS%\phase45-report.err.log
if %P45%==1 %PY% -u experiments\phase45_expect.py > %LOGS%\phase45-expect.out.log 2> %LOGS%\phase45-expect.err.log
if %P45%==1 %PY% -u experiments\phase45_tables.py > %LOGS%\phase45-tables.out.log 2> %LOGS%\phase45-tables.err.log
if %P45%==0 echo %date% %time% phase 45 skipped: a wave of the survey or the price indices are missing >> %LOGS%\run_all.out.log
echo %date% %time% phase 45 done; all done >> %LOGS%\run_all.out.log
