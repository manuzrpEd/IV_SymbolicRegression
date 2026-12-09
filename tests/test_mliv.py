import numpy as np
import pytest

from symiv.baselines.mliv import _Features, fit_deepiv_timed, fit_kiv_tuned, fit_rkhs_minimax
from symiv.baselines.npiv import fit_kiv
from symiv.criteria.instruments import gaussian_kernel, median_bandwidth  # the reference kernel
from symiv.dgp import conditional_mean, simulate


def rms_error(f_hat, s):
    return np.sqrt(np.mean((f_hat(s.X) - s.f0) ** 2)) / s.f0.std()


def test_features_reproduce_the_kernel():
    rng = np.random.default_rng(0)
    S = rng.standard_normal((150, 1))
    phi = _Features.fit(S, (0.9,), 150, rng, linear=2.0)
    F = phi(S)
    K = gaussian_kernel(S, S, 0.9) + 2.0 * (1.0 + S @ S.T)
    assert np.max(np.abs(F @ F.T - K)) < 1e-6
    three = _Features.fit(S, (0.1, 1.0, 10.0), 150, rng)(S)
    K3 = np.mean([gaussian_kernel(S, S, h) for h in (0.1, 1.0, 10.0)], axis=0)
    assert np.max(np.abs(three @ three.T - K3)) < 1e-6


def test_kiv_feature_form_is_the_dual_form_of_fit_kiv():
    # Same split, same bandwidths, penalties held fixed: the two computations give the same function.
    s = simulate("D1", "saturation", n=400, seed=3)
    lam, xi = 1e-3, 1e-3
    dual = fit_kiv(s.X, s.y, s.Z, seed=3, lambdas=np.array([lam]), xis=np.array([xi]))
    feat = fit_kiv_tuned(s.X, s.y, s.Z, seed=3, lambdas=[lam], xis=[xi], hx_scales=(1.0,), linear=0.0, crossfit=False,
                         center=False, landmarks=400)
    grid = np.exp(np.linspace(-3, 3, 50))[:, None]
    assert np.max(np.abs(dual(grid) - feat(grid))) < 1e-3 * np.abs(dual(grid)).max()


def test_mmr_feature_form_is_the_closed_form_of_the_paper():
    # alpha = (L W L + lam L)^{-1} L W y with W = K_Z / n^2 (Zhang et al., below their equation 8).
    s = simulate("D1", "saturation", n=200, seed=4)
    n, lam = 200, 1e-4
    fit = fit_rkhs_minimax(s.X, s.y, s.Z, seed=4, lams=[lam], hx_scales=(1.0,), z_scales=(1.0,), linear=0.0, landmarks=n)
    t = fit.scaler(np.log(s.X))
    z = (s.Z - s.Z.mean(0)) / s.Z.std(0)
    L = gaussian_kernel(t, t, fit.info["hx"])
    W = gaussian_kernel(z, z, fit.info["hz"]) / n**2
    yc = s.y - s.y.mean()
    alpha = np.linalg.lstsq(L @ W @ L + lam * L, L @ W @ yc, rcond=1e-12)[0]
    assert np.max(np.abs(L @ alpha + s.y.mean() - fit(s.X))) < 1e-3 * np.abs(s.y).max()


def test_bandwidths_are_the_median_distances():
    s = simulate("D1", "log", n=500, seed=1)
    fit = fit_rkhs_minimax(s.X, s.y, s.Z, seed=1)
    t = np.log(s.X)
    assert fit.info["hx"] == pytest.approx(median_bandwidth((t - t.mean()) / t.std(), np.random.default_rng(1)), rel=0.2)


@pytest.mark.parametrize("fit_fn", [fit_kiv_tuned, fit_rkhs_minimax])
def test_new_baselines_are_close_to_f0_and_better_than_the_conditional_mean(fit_fn):
    s = simulate("D1", "log", n=2000, seed=0)
    fit = fit_fn(s.X, s.y, s.Z, seed=0)
    cm_error = np.sqrt(np.mean((conditional_mean(s) - s.f0) ** 2)) / s.f0.std()
    assert rms_error(fit, s) < 0.5 * cm_error
    assert rms_error(fit, s) < 0.2
    assert np.all(np.isfinite(fit(np.array([[1e-3], [1.0], [1e3]]))))
    again = fit_fn(s.X, s.y, s.Z, seed=0)
    assert np.array_equal(fit(s.X), again(s.X))  # the seed fixes the split, the folds and the landmarks


def test_tuned_kiv_reports_its_penalties():
    s = simulate("D1", "power", n=1000, seed=2)
    fit = fit_kiv_tuned(s.X, s.y, s.Z, seed=2)
    assert len(fit.info["halves"]) == 2 and len(fit.parts) == 2
    for h in fit.info["halves"]:
        assert h["lam"] > 0 and h["xi"] > 0 and h["hx_scale"] in (0.5, 1.0, 2.0)
    with pytest.raises(ValueError):
        fit_kiv_tuned(np.ones((10, 2)), np.ones(10), np.ones((10, 1)))


@pytest.mark.slow
def test_deepiv_wrapper_runs():
    pytest.importorskip("torch")
    s = simulate("D1", "log", n=1000, seed=0)
    fit = fit_deepiv_timed(s.X, s.y, s.Z, seed=0, max_epochs=20)
    assert np.all(np.isfinite(fit(s.X)))
