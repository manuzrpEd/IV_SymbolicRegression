"""Tests of symiv.procedure.fit_p, the procedure P of the paper in one call.

The key test reproduces a saved run of the evaluation over d and n without running PySR: a trial sample of
experiments/phase26.py is drawn with that script's own code, and fit_p, given the run's search fronts (its search
cache) and its work seed, must return the run's candidates, selection, criterion value, report and verdict as recorded
in experiments/phase26/trial/runs.jsonl. The exogenous, clustered path is checked the same way against the smoke test
of the two-regressor application (experiments/phase28/smoke2, one half of its hold-out, which the application runs up
to the selection), when the survey file is available locally. The scripts are imported here only to draw samples and
read records; the package does not import them.

Run time: the default tests take about two minutes per reproduced run (more on a loaded machine); the one-regressor
reproduction is marked slow (`pytest -m slow tests/test_procedure.py`), and a short real search, which needs PySR and
Julia, is marked julia (`pytest -m julia tests/test_procedure.py`)."""

import os

for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):  # as the runs did (phase25_common), before NumPy loads
    os.environ.setdefault(_v, "1")

import importlib  # noqa: E402
import subprocess  # noqa: E402
import sys  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import pytest  # noqa: E402
import sympy as sp  # noqa: E402

from symiv.procedure import VERDICTS, Formula, canon, fit_p  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
EXPERIMENTS = ROOT / "experiments"
TRIAL_INDEX = 1_990_500
CODE_SOURCES = {"lib": "library", "T": "template", "c1": "search1", "c2": "search2", "c3": "search3"}  # run_task's names


def script(name: str):
    """An experiment script, imported for its sampling and reading code only."""
    if str(EXPERIMENTS) not in sys.path:
        sys.path.insert(0, str(EXPERIMENTS))
    return importlib.import_module(name)


def as_sources(code_names) -> tuple:
    return tuple(sorted(CODE_SOURCES[s] for s in code_names))


def median_point(X: np.ndarray):
    """The vector of the sample medians of the regressors (a number for one regressor)."""
    med = np.median(X, axis=0)
    return float(med[0]) if len(med) == 1 else med


# ------------------------------------------------------------------ fast tests


def test_formula_value_derivatives_and_elasticities():
    f = Formula("1.5*x0**0.3*x1**0.5", 2)
    x = np.array([2.0, 3.0])
    assert f.value(x) == pytest.approx(1.5 * 2**0.3 * 3**0.5, rel=1e-12)
    assert f.log_derivatives(x) == pytest.approx(np.array([0.3, 0.5]) * f.value(x), rel=1e-6)
    assert f.elasticities(x) == pytest.approx([0.3, 0.5], rel=1e-6)
    P = np.array([[1.0, 1.0], [2.0, 3.0], [0.5, 4.0]])
    assert f(P).shape == (3,) and f.log_derivatives(P).shape == (3, 2) and f.elasticities(P).shape == (3, 2)
    with pytest.raises(ValueError):
        f.value([1.0, 2.0, 3.0])
    g = Formula("1.0 + 2.0*log(x0)", 1)  # one regressor: a scalar is a point, a vector is several points
    assert g.value(2.0) == pytest.approx(1.0 + 2.0 * np.log(2.0), rel=1e-12)
    assert g.value([1.0, 2.0]).shape == (2,)
    assert g.elasticities(2.0, kind="log") == pytest.approx([2.0], rel=1e-6)
    assert g.elasticities([2.0, 3.0], kind="log").shape == (2, 1)
    w = Formula("0.5 - 0.1*log(x0)", 1)  # a budget share: the expenditure elasticity is 1 + (dw/dlog x)/w
    assert w.elasticities(2.0, kind="share")[0] == pytest.approx(1.0 - 0.1 / (0.5 - 0.1 * np.log(2.0)), rel=1e-6)
    assert np.isnan(w.elasticities(np.exp(6.0), kind="level")[0])  # w < 0 there: no elasticity
    assert np.isnan(w.elasticities(2.0, kind="level", floor=1.0)[0])
    with pytest.raises(ValueError):
        w.elasticities(2.0, kind="other")


def test_candidates_are_merged_by_sympy_string():
    assert canon("x0*1.5") == canon("1.5*x0") == "1.5*x0"
    assert canon("log(x0) + 0.5") == canon("0.5 + log(x0)")


def test_inputs_are_checked():
    rng = np.random.default_rng(0)
    X, y, Z = np.exp(rng.standard_normal((60, 2))), rng.standard_normal(60), rng.standard_normal((60, 2))
    with pytest.raises(ValueError, match="positive"):
        fit_p(-X, y, Z, fronts=[])
    with pytest.raises(ValueError, match="rows"):
        fit_p(X, y[:50], Z, fronts=[])
    with pytest.raises(ValueError, match="exogenous"):
        fit_p(X, y, Z, exogenous=[2], fronts=[])
    with pytest.raises(ValueError, match="cluster"):
        fit_p(X, y, Z, cluster=np.arange(10), fronts=[])
    with pytest.raises(ValueError, match="finite"):
        fit_p(X, np.where(np.arange(60) == 3, np.nan, y), Z, fronts=[])


def test_importing_the_module_loads_neither_pysr_nor_julia():
    code = "import sys, symiv.procedure; print('pysr' in sys.modules, 'juliacall' in sys.modules)"
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True).stdout.split()
    assert out == ["False", "False"]


# ------------------------------------------------------------------ a run of the evaluation over d and n


@pytest.fixture(scope="module", params=[
    pytest.param((2, "cobb_douglas", 250), id="d2-cobb_douglas-n250"),
    pytest.param((1, "ghump", 250), id="d1-ghump-n250", marks=pytest.mark.slow),
])
def phase26_run(request):
    """fit_p on a trial sample of experiments/phase26.py with that run's fronts and work seed, and the run's record."""
    d, law, n = request.param
    P26 = script("phase26")
    recs = [r for r in P26.read(P26.OUT_DIR / "trial" / "runs.jsonl") if "error" not in r and P26.key(r) == (d, law, n, "hom", TRIAL_INDEX)]
    assert recs, "the trial record is missing"
    rec = recs[-1]  # the last successful record of the unit, as the script's analysis reads it
    assert not rec["original"]  # no arm O: P's candidates are all the candidates of the run, in the same order
    u = {k: rec[k] for k in ("d", "law", "group", "n", "cell", "index", "original")}
    s, _ = P26.draw(u)
    assert s.params["seed_text"] == rec["seed_text"]
    cache = {r["name"]: r for r in P26.read(P26.cache_file(u, True)) if "error" not in r}
    fronts = [cache[g]["exprs"] for g in P26.SRC_C]
    assert [len(f) for f in fronts] == [rec["searches"][g]["n"] for g in P26.SRC_C]
    assert [cache[g]["random_state"] for g in P26.SRC_C] == [rec["searches"][g]["random_state"] for g in P26.SRC_C]
    res = fit_p(s.X, s.y, s.Z, seed=rec["work_seed"], fronts=fronts)
    return res, rec, s


def test_reproduces_the_selection_of_a_phase26_run(phase26_run):
    res, rec, _ = phase26_run
    P = rec["sets"]["P"]
    assert res.found == P["found"]  # the selected candidate as proposed
    assert res.formula == P["expr"]  # at its refitted constants
    assert res.score == pytest.approx(P["score"], rel=1e-9)
    assert res.J == pytest.approx(P["J"], rel=1e-9)
    assert (res.n_constants, res.nodes, res.sources) == (P["p"], P["nodes"], as_sources(P["origin"]))
    assert (res.n_candidates, res.n_finite) == (P["n_candidates"], P["n_finite"])
    assert res.K == rec["K"]
    assert [r["name"] for r in res.library[:10]] == rec["lib_top"]


def test_reproduces_every_candidate_of_a_phase26_run(phase26_run):
    res, rec, _ = phase26_run
    assert [c.expr for c in res.candidates] == [c["expr"] for c in rec["cands"]]  # the merge and its order
    for c, r in zip(res.candidates, rec["cands"]):
        assert (c.sources, c.nodes, c.n_constants, c.fitted) == (as_sources(r["src"]), r["nodes"], r["p"], r["fitted"])
        assert c.score == pytest.approx(r["score"], rel=1e-9) and c.J == pytest.approx(r["J"], rel=1e-9)
    assert [c.expr for c in res.candidates if c.selected] == [res.found]
    assert res.ranked()[0].expr == res.found


def test_reproduces_the_report_and_the_verdict_of_a_phase26_run(phase26_run):
    res, rec, _ = phase26_run
    P = rec["sets"]["P"]
    assert not res.errors
    assert res.report_verdict == P["verdict"] and res.verdict == VERDICTS[P["verdict"]]
    assert (res.positive, res.amended) == (P["positive"], P["amended"])
    assert res.positive == (res.amended if res.d == 1 else res.report_verdict == "identified")
    assert res.S_selected == pytest.approx(P["S_selected"], rel=1e-9)
    assert res.critical == pytest.approx(P["critical"], rel=1e-12)
    assert res.max_distance == pytest.approx(P["max_distance"], rel=1e-9, abs=1e-12)
    assert res.n_in_set == P["n_in_set"]
    assert res.report.first_stage.F == pytest.approx(P["first_stage_F"], rel=1e-9)
    assert set(res.check) == set(P["check"])
    for k, v in P["check"].items():
        assert res.check[k] == pytest.approx(v, rel=1e-9, abs=1e-12)


def test_the_screened_set_of_a_phase26_run(phase26_run):
    res, _, s = phase26_run
    rep = res.report
    selected_in = rep.S_selected <= rep.critical
    assert len(res.screen) == res.n_in_set + selected_in
    assert [m.S for m in res.screen] == sorted(m.S for m in res.screen)
    assert all(m.S <= rep.critical for m in res.screen)
    assert {m.candidate for m in res.screen if m.role == "candidate"} == {ch.expr for ch in rep.candidates if ch.in_set}
    assert [m.S for m in res.screen if m.role == "selected"] == ([rep.S_selected] if selected_in else [])
    assert 1 <= res.n_distinct == sum(m.same_as is None for m in res.screen) <= len(res.screen)
    for i, m in enumerate(res.screen):
        assert m.same_as is None or (m.same_as < i and res.screen[m.same_as].same_as is None and m.same_distance <= 0.01)
    by_expr = {ch.expr: ch for ch in rep.candidates}
    for c in res.candidates:
        if c.expr in by_expr:
            assert (c.S, c.in_set) == (by_expr[c.expr].S, by_expr[c.expr].in_set)
        elif c.S is not None:  # the selected form, which the report tests once
            assert (c.S, c.in_set) == (rep.S_selected, selected_in)
    # ranges of functionals over the screen, each form at its own S minimizer
    med = median_point(s.X)
    values = res.screen_values(lambda f: f.value(med))
    assert len(values) == len(res.screen) and all(v is not None for v in values)
    lo, hi = res.screen_range(lambda f: f.value(med))
    assert lo == min(values) and hi == max(values)
    if selected_in:
        own = next(m for m in res.screen if m.role == "selected").formula
        for j in range(res.d):
            lo, hi = res.screen_range(lambda f: f.log_derivatives(med)[j])
            assert lo <= own.log_derivatives(med)[j] <= hi


def test_helpers_of_the_selected_formula(phase26_run):
    res, rec, s = phase26_run
    med = median_point(s.X)
    v = res.value(med)
    assert isinstance(v, float) and v == pytest.approx(float(res.predict(np.atleast_2d(med).reshape(1, -1))[0]), rel=1e-12)
    D = res.log_derivatives(med)
    assert D.shape == (res.d,)
    assert res.elasticities(med, kind="log") == pytest.approx(D, rel=1e-12)
    if v > 0:
        assert res.elasticities(med) == pytest.approx(D / v, rel=1e-12)
    assert res.predict(s.X) == pytest.approx(Formula(rec["sets"]["P"]["expr"], res.d)(s.X), rel=1e-12)
    if rec["law"] == "cobb_douglas":  # the selected formula A x0^a x1^b: its elasticities are its exponents
        powers = sp.sympify(res.formula).as_powers_dict()
        exps = [float(powers[sp.Symbol(f"x{j}")]) for j in range(res.d)]
        assert res.elasticities(med) == pytest.approx(exps, rel=1e-6)
        assert res.elasticities(s.X[:5]) == pytest.approx(np.tile(exps, (5, 1)), rel=1e-6)


# ------------------------------------------------------------------ the searches (PySR and Julia)


@pytest.mark.julia
def test_searches_run_and_their_fronts_repeat_the_fit():
    """fit_p without fronts runs the searches; their fronts, passed back, repeat the fit. A short search (3
    iterations), not P's; one Julia thread."""
    pytest.importorskip("pysr")
    from symiv.derived_seeds import derived_seed

    rng = np.random.default_rng(3)
    z, v = rng.standard_normal(200), rng.standard_normal(200)
    x = np.exp(z + v)
    y = 1.0 + 2.0 * np.log(x) + 0.8 * v + 0.5 * rng.standard_normal(200)
    res = fit_p(x, y, z, seed=5, n_searches=1, niterations=3, maxsize=10, julia_threads=1, report=False)
    assert len(res.fronts) == 1 and len(res.fronts[0]) == res.searches[0]["n"] > 0
    assert res.searches[0]["random_state"] == derived_seed("symiv.procedure/search", 5, 1)
    assert any("search1" in c.sources for c in res.candidates)
    again = fit_p(x, y, z, seed=5, fronts=res.fronts, report=False)
    assert again.searches == [] and again.fronts == res.fronts
    assert [c.expr for c in again.candidates] == [c.expr for c in res.candidates]
    assert (again.formula, again.score) == (res.formula, res.score)


# ------------------------------------------------------------------ the exogenous, clustered path: the application


def test_exogenous_clustered_path_reproduces_the_application_smoke_test():
    """One half of the hold-out of the smoke test of experiments/phase28_enigh2.py (3,000 households, x1 = household
    size exogenous, moments clustered by primary sampling unit), where the application runs P up to the selection."""
    pytest.importorskip("pandas")
    if not (ROOT / "data" / "enigh2022.csv").exists():
        pytest.skip("the survey file of the application (data/enigh2022.csv) is kept locally only")
    P28 = script("phase28_enigh2")
    out = EXPERIMENTS / "phase28" / "smoke2"
    recs = [r for r in P28.P26.read(out / "runs.jsonl") if "error" not in r and (r["share"], r["sample"]) == ("food_home", "half1")]
    assert recs, "the smoke-test record is missing"
    rec = recs[-1]
    u = dict(share="food_home", sample="half1", rows=rec["rows"])
    X, y, Z, psu = P28.arrays(u)
    assert rec["work_seed"] == P28.work_seed(u) and rec["n"] == len(y) and rec["psus"] == len(np.unique(psu))
    cache = {r["name"]: r for r in P28.P26.read(out / "search_cache" / "food_home_half1.jsonl") if "error" not in r}
    fronts = [cache[g]["exprs"] for g in P28.P26.SRC_C]
    res = fit_p(X, y, Z, exogenous=list(P28.EXOGENOUS), cluster=psu, seed=rec["work_seed"], fronts=fronts, report=False)
    P = rec["sets"]["P"]
    assert res.clustered and res.exogenous == (1,) and res.K == rec["K"]
    assert res.first_step.info == rec["cf_info"]
    assert (res.found, res.formula) == (P["found"], P["expr"])
    assert res.score == pytest.approx(P["score"], rel=1e-9)
    assert (res.n_candidates, res.n_finite) == (P["n_candidates"], P["n_finite"])
    assert [c.expr for c in res.candidates] == [c["expr"] for c in rec["cands"]]
    for c, r in zip(res.candidates, rec["cands"]):
        assert c.score == pytest.approx(r["score"], rel=1e-9)
        assert (c.theta is None) == (r["theta"] is None)
        if c.theta is not None:
            assert c.theta == pytest.approx(np.array(r["theta"]), rel=1e-9, abs=1e-12)
    assert res.report is None and res.verdict is None and res.positive is None and res.screen is None
