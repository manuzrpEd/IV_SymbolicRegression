"""Phase 21: the chronology of the five evaluations, as the git history and the run logs record it. NOT PRE-SPECIFIED.

    python experiments/phase21_chronology.py        # -> phase21/chronology.md

Why. A referee of the fourth round asks for one table that says, for each evaluation, which parts of the method
were fixed when it was specified and which were changed afterwards, which laws were new, which outcome was the
pre-specified primary one and whether it was met, and which numbers of the abstract and of the introduction are
pre-specified outcomes. This script writes that table.

What is read from the repository when the script runs (and printed with its source, so that it can be checked):
the commit and the date of the first version of each specification (`git log --diff-filter=A` on
`experiments/phaseNN.py`), every later commit that touches that file or a file of the method
(`src/symiv/selection.py`, `gmm.py`, `identification.py`, `templates.py`, `reduced_form.py`, `search.py`,
`experiments/phase4.py`), the commit that added the records, and the first line with a time stamp of the run log
where the log has one (`logs/phaseNN_run.log`; the log of Phase 12 has none, and the start of its search is
estimated as the time the log was last written minus the sum of the search times that it prints).

What is written by hand in this file, from the docstrings of the specifications, README section 11 and the paper
(`paper/main.tex`, `paper/sections/introduction.tex`), and is a reading, not a computation: what each evaluation
fixed and changed, which laws were new, whether the primary outcome was met, and the classification of the numbers
of the abstract and of the introduction. The counts quoted were checked against the records by
`experiments/phase21_reanalysis.py --part check`.
"""
from __future__ import annotations

import re
import subprocess
from datetime import datetime, timedelta
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "experiments" / "phase21" / "chronology.md"
METHOD_FILES = ("src/symiv/selection.py", "src/symiv/gmm.py", "src/symiv/identification.py", "src/symiv/templates.py",
                "src/symiv/reduced_form.py", "src/symiv/search.py", "src/symiv/expressions.py", "src/symiv/criteria/criterion.py",
                "src/symiv/criteria/instruments.py", "src/symiv/baselines/npiv.py", "src/symiv/dgp/designs.py", "experiments/phase4.py")
EVALS = {1: ("phase12", "logs/phase12-search.log"), 2: ("phase14", "logs/phase14_run.log"), 3: ("phase15", "logs/phase15_run.log"),
         4: ("phase16", "logs/phase16_run.log"), 5: ("phase17", "logs/phase17_run.log")}


def git(*args: str) -> list[str]:
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, encoding="utf-8").stdout.splitlines()


def commits(path: str, *extra: str) -> list[tuple[str, str]]:
    """(hash, ISO date) of the commits that touch `path`, newest first."""
    return [tuple(line.split(" ", 1)) for line in git("log", "--format=%h %ad", "--date=iso", *extra, "--", path)]


def first_run(log: str) -> str:
    p = ROOT / log
    if not p.exists():
        return "log not found"
    text = p.read_text(encoding="utf-8", errors="replace").splitlines()
    m = re.match(r"(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d)", text[0]) if text else None
    if m:
        return f"{m.group(1)} (first line of `{log}`)"
    secs = sum(int(m.group(1)) for line in text if (m := re.search(r"seed=\s*\d+\s+(\d+)s", line)))
    end = datetime.fromtimestamp(p.stat().st_mtime)
    return (f"about {(end - timedelta(seconds=secs)):%Y-%m-%d %H:%M} (estimate: `{log}` has no time stamp; it was last written {end:%Y-%m-%d %H:%M:%S} "
            f"and prints {secs / 3600:.2f} h of searches run one after another)")


def main() -> None:
    L: list[str] = []
    w = L.append
    w("# Phase 21: chronology of the five evaluations\n")
    w("NOT PRE-SPECIFIED. Written by `experiments/phase21_chronology.py` after the five evaluations had been read. The dates and commits are read "
      "from the git history and the run logs when the script runs; the rest is a reading of the specifications (the docstrings of "
      "`experiments/phase12.py`, `phase14.py`, `phase15.py`, `phase16.py`, `phase17.py`), of README section 11 and of the paper.\n")

    w("## 1. Dates and commits (read from the repository)\n")
    w("| Evaluation | Specification | Commit of the specification | Its date | Later commits that touch the specification | Start of the first search | "
      "Commit that added the records | Its date |")
    w("|---|---|---|---|---|---|---|---|")
    spec_dates = {}
    for ev, (ph, log) in EVALS.items():
        spec = f"experiments/{ph}.py"
        hist = commits(spec)
        added = commits(spec, "--diff-filter=A")
        h, d = added[-1] if added else ("?", "?")
        spec_dates[ev] = d
        later = [c for c in hist if c[0] != h]
        rec = commits(f"experiments/{ph}/runs.jsonl", "--diff-filter=A")
        rh, rd = rec[-1] if rec else ("?", "?")
        w(f"| {ev} | `{spec}` | `{h}` | {d} | {', '.join(f'`{c[0]}` {c[1]}' for c in later) or 'none'} | {first_run(log)} | `{rh}` | {rd} |")
    w("")
    w("Other files committed with or after a specification:\n")
    for path, what in (("experiments/phase12/laws.json", "laws of Evaluation 1"), ("experiments/phase12_report.py", "report script of Evaluation 1"),
                       ("experiments/phase12/DECISION.md", "rule that names the method's candidate set"),
                       ("experiments/phase14/laws.json", "laws of Evaluation 2"), ("experiments/phase15/laws.json", "laws of Evaluations 3 and 4"),
                       ("src/symiv/reduced_form.py", "the check"), ("experiments/phase15_exploration.py", "exploration on which the check and its threshold were chosen"),
                       ("experiments/phase15/exploration.jsonl", "records of that exploration"), ("experiments/phase17/laws.json", "laws of Evaluation 5"),
                       ("experiments/phase17_size.py", "size study"), ("experiments/phase17_sensitivity.py", "sensitivity study")):
        hist = commits(path)
        w(f"- `{path}` ({what}): " + ("; ".join(f"`{h}` {d}" for h, d in reversed(hist)) or "not in the history") + ".")
    w("")
    w("Last commit of each file of the method (a date before the specification of Evaluation 1 means that the file was the same in all five):\n")
    w("| File | Commits since 2026-12-01, oldest first | Changed after the specification of Evaluation 1? |")
    w("|---|---|---|")
    for path in METHOD_FILES:
        hist = list(reversed(commits(path)))
        recent = [c for c in hist if c[1] >= "2026-12-01"]
        after = [c for c in hist if c[1] > spec_dates[1]]
        w(f"| `{path}` | {'; '.join(f'`{h}` {d[:16]}' for h, d in recent) or 'none (last: ' + (hist[-1][1][:10] if hist else '?') + ')'} | "
          f"{'yes: ' + ', '.join(f'`{h}` {d[:16]}' for h, d in after) if after else 'no'} |")
    w("")
    w("Two facts of the history that the table above does not make plain. (i) `experiments/phase15_exploration.py` and its records entered the "
      "repository in the commit of the paper that followed the third evaluation, after the specification of Evaluation 3 and after its results; the "
      "specification of Evaluation 3 quotes the counts of that exploration (113 of 200 and 111; 348 of 371 and 343) and the check itself "
      "(`src/symiv/reduced_form.py`) was committed with the specification, but the script that produced the counts was not public before the test. "
      "(ii) The report script of Evaluation 1 and the rule that names the method were committed after the specification, while the searches were "
      "running; the history shows that they precede the commit of the search records, and cannot show that no result had been looked at.\n")

    w("## 2. What each evaluation fixed, changed and reused (a reading of the specifications)\n")
    w("| | Evaluation 1 (Phase 12) | Evaluation 2 (Phase 14) | Evaluation 3 (Phase 15) | Evaluation 4 (Phase 16) | Evaluation 5 (Phase 17) |")
    w("|---|---|---|---|---|---|")
    rows = [
        ("Role in the sequence",
         "Developmental for the candidate set (it decided it); a replication on new samples for 460 runs; out of sample in its laws for 288 runs (12 random laws)",
         "First evaluation of the final procedure outside the formula class; also the runs on which the check was later designed",
         "Initial validation of the amended verdict",
         "Same laws as Evaluation 3 on new samples and cells: not an independent validation across laws",
         "External validation of the amended verdict: every law outside the class new, three of four families new"),
        ("Selection rule (GMM refit, pilot weight, J + BIC + node term, w = 0.5)",
         "Fixed (chosen in development, Phases 8, 9 and 11)", "Unchanged", "Unchanged", "Unchanged", "Unchanged"),
        ("Candidate set of the method",
         "Six sets compared; (c) plain front + templates declared primary in the specification; which set the paper calls the method was decided by this "
         "evaluation's result under a rule committed during its searches (`phase12/DECISION.md`). The procedure had been developed with the pool (a)",
         "(c), unchanged", "(c), unchanged", "(c), unchanged", "(c), unchanged; (b), (e) and (a) compared in two cells as a secondary outcome"),
        ("Report (S test at 95%, trimmed distance, tau = 0.2, two guards)",
         "Fixed (code of 2026-12-04)", "Unchanged", "Unchanged", "Unchanged", "Unchanged"),
        ("Check (control-function deviation) and threshold 0.10",
         "Did not exist", "Did not exist. Designed afterwards on the runs of Evaluations 1 and 2, threshold chosen there",
         "Fixed in the specification; first test", "Unchanged", "Unchanged"),
        ("Accuracy threshold for \"right\"",
         "0.1 in the report script committed during the searches; the count at 0.2 (352 of 371) was made after the results",
         "0.1 and 0.2 both in the specification", "0.2 primary, 0.1 beside it", "0.2", "0.2 primary, 0.1 secondary"),
        ("Laws: new",
         "12 random laws of the grammar (drawn with a screen); design D9 new",
         "11 laws outside the class (5 written by hand, 6 drawn); 30 random laws of the grammar",
         "12 laws outside the class (4 written by hand, 8 drawn from the wave family of Evaluation 2 with new draws)",
         "None",
         "32 laws outside the class, drawn without screening, 8 from each of four families (the wave family of Evaluations 2 and 3 with new draws; steps, level, bump new)"),
        ("Laws: reused",
         "4 textbook laws and the two-regressor law (development, Phases 2 to 11); 4 held-out laws (Phase 9)",
         "None", "4 textbook laws", "All 16 of Evaluation 3 (12 outside the class, 4 textbook)", "4 textbook laws"),
        ("Cells new for the verdict under test",
         "D9", "medium instrument, heteroskedastic error, n = 8,000", "D2 for the check; strong, het and D9 had been used in the exploration",
         "n = 8,000, het at n = 8,000, medium instrument at both sizes", "D7, D8 (and n = 8,000 for these laws)"),
        ("Pre-specified primary outcome",
         "Recovery of the form, by candidate set: (c) against (a), (b), (f), on laws on and off the menu",
         "(1) Error of the selected function against the cross-validated sieve, share of runs and by law; (2) share of concordant runs farther than 0.1 and 0.2",
         "(1) Share of amended positive verdicts within 0.2 (and 0.1), beside the report alone; (2) right verdicts withheld",
         "Share of amended positive verdicts within 0.2, pooled over four cells, beside the report alone",
         "P1: share of amended positive verdicts within 0.2, pooled; P2: the mean over laws of that share"),
        ("Result on the primary outcome",
         "(c) 253 of 688, (a) 242, p = 0.33. Expectation (c) >= (a): held on the menu and held-out laws, failed on the random laws. (b) >= (c) on the menu: held "
         "(68% against 62%). (c) > (b), (f) off the menu: held",
         "254 of 440 closer than the sieve, 6 of 11 laws: no advantage detected. 39 of 200 concordant runs farther than 0.2 (80% within, below 95% as expected). "
         "Two expectations failed: the law with a localized wave, and recovery of the new random laws (0 of 180 against about 6% expected)",
         "98 of 101 (97%) against at least 95% expected: met. Report alone 155 of 201 (77%). Kept 98 of 155 (63%), within the expected half to three quarters",
         "50 of 53 (94%) against at least 95% expected: not met, by one run",
         "P1: 301 of 347 (87%) against at least 90%: not met. P2: 72% over 29 laws against at least 85%: not met"),
        ("Expectations in all (as the paper counts them)",
         "3; one failed in part", "Two failed, the others held", "All held but one part of one (textbook laws in D2)", "5; one failed (the first)",
         "7; two failed (the two primary) and one failed in one of three parts"),
    ]
    for r in rows:
        w("| " + " | ".join(r) + " |")
    w("")
    w("Read across the rows: the selection rule and the report were not changed after the specification of Evaluation 1. Two things were: the candidate "
      "set that the paper calls the method (settled by Evaluation 1, by a rule committed before its results) and the verdict (amended after Evaluation 2 "
      "with a check designed on the runs of Evaluations 1 and 2). The amended verdict has therefore one initial validation (Evaluation 3), one repetition "
      "on the same laws (Evaluation 4) and one validation on new laws (Evaluation 5), and it met its primary expectation in the first only.\n")

    w("## 3. The numbers of the abstract (`paper/main.tex`)\n")
    w("| Number | Evaluation | Status in the specification |")
    w("|---|---|---|")
    for r in [
        ("505 of 688 closer than the sieve", "1", "Secondary outcome (the error of the selected function next to the sieve's). The count of runs in which the method is below the "
         "sieve is a column of `phase12_report.py`, committed during the searches, not of the docstring of the specification"),
        ("253 with the form of the law", "1", "Primary outcome (recovery of the form, set (c))"),
        ("463 of 960 and 46 of 160 closer than the cross-validated sieve", "5", "Secondary outcome, with expectation (5)"),
        ("\"about three times more accurate\" (control-function regression where its condition holds)", "5",
         "A ratio of two medians of a secondary outcome (the table of baselines by cell); the ratio itself and the pooling of the cells in which the "
         "condition holds are not named in the specification. No expectation was written for this baseline"),
        ("420 of 637 (report alone within 0.2)", "5", "Primary outcome P1, the comparison term"),
        ("98 of 101", "3", "Primary outcome (1)"),
        ("50 of 53", "4", "Primary outcome"),
        ("301 of 347, 90% expected", "5", "Primary outcome P1 and expectation (1)"),
        ("72% by law, 85% expected", "5", "Primary outcome P2 and expectation (2)"),
        ("amended verdict given in 31% of runs", "5", "Secondary outcome, with expectation (4)"),
        ("Engel curve: opposite curvature; share and elasticity at the median determined more closely than the curvature", "application",
         "Not an outcome of any specification. The functionals of the Engel curve were not pre-specified (README section 11, Phase 17). The abstract's sentence "
         "\"the counts that follow are outcomes named in those specifications\" precedes it and does not cover it"),
    ]:
        w("| " + " | ".join(r) + " |")
    w("")
    w("## 4. The numbers of the introduction (`paper/sections/introduction.tex`)\n")
    w("| Number | Evaluation | Status |")
    w("|---|---|---|")
    for r in [
        ("positive verdict wrong \"in one run in five\" (39 of 200)", "2", "Primary outcome (2)"),
        ("\"one in twenty-five on twelve new laws in two further simulations\" (6 of 154 = 3 of 101 and 3 of 53 pooled)", "3 and 4",
         "NOT a pre-specified outcome: each evaluation specified its own share; the pooled rate over two evaluations that share their laws is a "
         "descriptive aggregate, and the text does not mark it"),
        ("\"from one in three to one in eight\" (217 of 637 to 46 of 347)", "5", "Primary outcome P1"),
        ("\"short of the one in ten that its specification expected\"", "5", "Expectation (1)"),
        ("\"it withholds about a third of the right positive verdicts\"", "3, 4 or 5",
         "The cost is primary outcome (2) of Evaluation 3 (57 of 155, 37%) and a secondary outcome of Evaluations 4 (20 of 70, 29%) and 5 (119 of 420, 28%). "
         "\"About a third\" is none of these counts as specified; pooled over the three it is 196 of 645 (30%), a descriptive aggregate"),
        ("505 (73%), 253 (37%), 16 of 288", "1", "Secondary; primary; primary by group of laws"),
        ("292 of 371 (79%) within 0.1", "1", "A column of the report script committed during the searches (\"the report against the truth\" is a secondary outcome in README section 11); "
         "the docstring of the specification does not name it"),
        ("352 of 371 (95%) within 0.2", "1", "NOT pre-specified; the text says so"),
        ("none of 80 weak-instrument runs concordant", "1", "A row of the table by verdict of the report script; secondary"),
        ("intervals contain the law in 46-58% of runs", "1", "From `phase12_inference.py`, a script committed during the searches; not in the docstring of the specification"),
        ("254 of 440 (58%); 6 of 11 laws", "2", "Primary outcome (1)"),
        ("derivative: medians 0.33 and 0.43", "2", "Secondary outcome (3)"),
        ("82 (41%) and 161 (80%) of 200", "2", "Primary outcome (2)"),
        ("0 of 180 on thirty new random laws", "2", "Secondary outcome (6)"),
        ("201 of 384; 155 (77%); 101; 98 (97%)", "3", "Primary outcome (1)"),
        ("57 of 155 withheld, 50 of them where the condition fails", "3", "Primary outcome (2); by setting: secondary"),
        ("textbook laws: 67 of 78 kept", "3", "Secondary"),
        ("96 of 288; 70 (73%); 53; 50 (94%)", "4", "Primary"),
        ("19 of 26 withheld under the heteroskedastic error; 1 of 44 elsewhere", "4", "Secondary (cost by cell); \"the other three cells\" pools three cells of the table"),
        ("637 of 1,120; 420 (66%); 347; 301 (87%); 72%", "5", "Primary P1 and P2"),
        ("31% of runs", "5", "Secondary"),
        ("463 of 960; 46 of 160", "5", "Secondary"),
        ("5 of 640 closer than the control-function regression where its condition holds, n = 2,000", "5",
         "A sum over four cells of a secondary outcome; the report of the specification gives the six cells pooled and each cell, not this group"),
        ("size 4.4% to 7.4%; true form left out in at most 3.8%", "5 (companion)", "Outcome of `phase17_size.py`, specified with the evaluation"),
        ("true form among the candidates in 57% of runs", "1", "NOT pre-specified; the text says so"),
        ("expectations failed: one of three in part, two, one part of one, one of five, two of seven with one part of a third", "1 to 5", "Counts of the written expectations"),
        ("32,007 households; functions differ by at most 0.05 in the share", "application", "Not an outcome of a specification"),
    ]:
        w("| " + " | ".join(r) + " |")
    w("")
    w("## 5. Numbers of the abstract and introduction that are not a pre-specified primary or secondary outcome\n")
    w("1. Introduction: \"lowered that rate to one in twenty-five on twelve new laws in two further simulations\". Pooled over Evaluations 3 and 4 (6 of 154), "
      "which share their twelve laws. Not marked as descriptive.\n"
      "2. Introduction: \"it withholds about a third of the right positive verdicts\". Matches no single specified count (37%, 29%, 28%); pooled 196 of 645 (30%). Not marked.\n"
      "3. Abstract: \"a regression that assumes it is about three times more accurate\". A ratio of medians over a group of cells; derived from a secondary outcome. "
      "It stands in the part of the abstract that says its counts are outcomes named in the specifications.\n"
      "4. Introduction: \"5 of the 640 runs at n = 2,000 in which the condition of that regression holds\". A sum of four specified cells; the grouping is not in the fixed report.\n"
      "5. Introduction: 352 of 371 (95%) and the 57% of runs with a true form among the candidates. Both marked in the text as not pre-specified.\n"
      "6. Introduction and abstract, Evaluation 1: 505 of 688, 292 of 371, none of 80, 46-58%. Outcomes of scripts committed during the searches "
      "(`phase12_report.py`, `phase12_inference.py`) under a secondary outcome that the specification names in general terms; the specific counts are not "
      "in the docstring of `phase12.py`. The paper's sentence \"We give outcomes that the specifications named\" holds for them only with that reading.\n"
      "7. Abstract and introduction: the statements on the Mexican survey. An application; its functionals were not pre-specified.\n")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
