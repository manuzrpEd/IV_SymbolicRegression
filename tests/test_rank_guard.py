import numpy as np

from symiv.criteria import gmm_criterion
from symiv.expressions import parametrize
from symiv.gmm import fit_gmm
from symiv.identification import identification_report
from symiv.rank_guard import effective_parameters, flag, guard_report, instrument_rank


def _data(n=4000, seed=0):
    rng = np.random.default_rng(seed)
    z = rng.integers(0, 4, n).astype(float)  # a four-point instrument
    v = rng.normal(size=n)
    x = np.exp(0.3 * z + 0.3 * v)
    y = 1 + 2 * np.log(x) + 0.5 * v + 0.3 * rng.normal(size=n)
    return x[:, None], y, z[:, None]


def test_instrument_rank_of_a_discrete_instrument():
    X, y, Z = _data()
    crit = gmm_criterion(Z)
    assert crit.K == 4 and instrument_rank(crit.A) == 4
    B = np.column_stack([np.ones(len(y)), Z, 2 * Z + 1, Z ** 2, Z ** 3, Z ** 4])  # six columns, four support points
    assert instrument_rank(B) == 4


def test_effective_parameters():
    X, y, Z = _data()
    A = gmm_criterion(Z).A
    line = parametrize("0.5 + 0.5*log(x0)", 1)
    assert effective_parameters(line, X, line.values, A) == 2
    redundant = parametrize("0.5*log(1.5*x0) + 0.7", 1)  # three constants, two directions
    assert redundant.n_constants == 3 and effective_parameters(redundant, X, redundant.values, A) == 2
    five = parametrize("0.5 + 0.5*x0 + 0.5*x0**2 + 0.5*x0**3 + 0.5*log(x0)", 1)
    assert effective_parameters(five, X, five.values, A) == 4  # capped by the rank of the instruments


def test_flag_and_guarded_verdict():
    X, y, Z = _data()
    crit = gmm_criterion(Z)
    four = "0.5 + 0.5*sqrt(x0) + 0.5*x0 + 0.5*x0**2"
    f4 = flag(four, X, crit.A)
    assert f4.p == 4 and not f4.testable and not f4.nominal and f4.restrictions_left == 0
    f2 = flag("1.0 + 2.0*log(x0)", X, crit.A)
    assert f2.testable and f2.nominal and f2.restrictions_left == 2

    form = parametrize(four, 1)
    fitted4 = str(form.expr(fit_gmm(form, X, y, crit).theta))
    rep = identification_report("1.0 + 2.0*log(x0)", [fitted4, "0.5 + 0.5*x0"], X, y, crit)
    flags = {ch.expr: flag(ch.expr, X, crit.A) for ch in rep.candidates}
    out = guard_report(rep, flag(rep.selected, X, crit.A), flags)
    assert fitted4 in out["not_testable"] and fitted4 not in out["non_rejected"]
    assert out["verdict"] in ("identified", "weakly identified", "rejected")
    # a selected formula with no restriction left never gets a positive verdict
    rep4 = identification_report(fitted4, ["1.0 + 2.0*log(x0)"], X, y, crit)
    out4 = guard_report(rep4, flag(rep4.selected, X, crit.A), {ch.expr: flag(ch.expr, X, crit.A) for ch in rep4.candidates})
    assert out4["verdict"] == "not testable" and not out4["selected_testable"]
