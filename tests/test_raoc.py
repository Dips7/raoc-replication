import numpy as np
import pytest

from raoc.events import (METHODS, LookaheadError, ReleaseSchedule, VintageStore,
                         ar_forecaster, conformal_radius, simulate, theorem1_bound)
from raoc.synthetic import adversarial_label_fn, generate, panel_label_fn

T = 300
SCHEDULES = [ReleaseSchedule.spread(K, dK) for K, dK in [(2, 2), (2, 8), (3, 4), (5, 8)]]
GAMMAS = [0.01, 0.05, 0.2]


def run(method, sched, scenario="stable", revision="news", seed=0, gamma=0.05):
    if scenario == "adversarial":
        return simulate(method, sched, T, adversarial_label_fn(sched.K), gamma=gamma)
    panel = generate(T, sched, scenario, revision, seed)
    return simulate(method, sched, T, panel_label_fn(panel), gamma=gamma,
                    forecaster=ar_forecaster(0.0, panel.params.phi))


def test_schedule_spread():
    assert ReleaseSchedule.spread(3, 8).lags == (1, 4, 8) or ReleaseSchedule.spread(3, 8).lags == (1, 5, 8)
    assert ReleaseSchedule.spread(5, 5).lags == (1, 2, 3, 4, 5)
    with pytest.raises(ValueError):
        ReleaseSchedule.spread(5, 4)


@pytest.mark.parametrize("sched", [ReleaseSchedule.spread(2, 4), ReleaseSchedule.spread(3, 8)])
def test_news_vs_noise_structure(sched):
    """News: R^(1) uncorrelated with Y^(1). Noise: R^(1) uncorrelated with Y^K."""
    K = sched.K
    n = generate(20000, sched, "stable", "news", 11).vintages
    z = generate(20000, sched, "stable", "noise", 11).vintages
    Rn, Rz = n[:, -1] - n[:, 0], z[:, -1] - z[:, 0]
    assert abs(np.corrcoef(Rn, n[:, 0])[0, 1]) < 0.03
    assert np.corrcoef(Rn, n[:, -1])[0, 1] > 0.2
    assert abs(np.corrcoef(Rz, z[:, -1])[0, 1]) < 0.03
    assert np.corrcoef(Rz, z[:, 0])[0, 1] < -0.2
    # total innovation variance is comparable across the two designs
    assert abs(n[:, -1].var() / z[:, -1].var() - 1) < 0.1


def test_conformal_radius_convention():
    s = np.arange(1.0, 10.0)
    assert conformal_radius(s, 1.0) == -np.inf
    assert conformal_radius(s, 0.0) == np.inf
    assert conformal_radius(np.empty(0), 0.1) == np.inf
    assert conformal_radius(s, 0.5) == 5.0  # ceil(0.5*10)=5th smallest


@pytest.mark.parametrize("sched", SCHEDULES)
@pytest.mark.parametrize("scenario", ["stable", "stress", "level_shift", "adversarial"])
def test_telescoping_identity(sched, scenario):
    r = run("ra_aci", sched, scenario)
    K = sched.K
    expected = r.gamma * (r.alpha_star - r.miss[:, K - 1])
    np.testing.assert_allclose(r.increments.sum(axis=1), expected, atol=1e-12)
    assert (r.miss >= 0).all()


@pytest.mark.parametrize("d", [1, 3, 6])
def test_k1_equivalence(d):
    sched = ReleaseSchedule((d,))
    panel = generate(T, sched, "stress", "news", 3)
    runs = [simulate(m, sched, T, panel_label_fn(panel), forecaster=ar_forecaster(0.0, 0.5))
            for m in ("ra_aci", "aci_first", "aci_mature")]
    for r in runs[1:]:
        np.testing.assert_array_equal(r.alpha, runs[0].alpha)
        np.testing.assert_array_equal(r.lo, runs[0].lo)


@pytest.mark.parametrize("sched", SCHEDULES)
@pytest.mark.parametrize("gamma", GAMMAS)
@pytest.mark.parametrize("scenario,revision,seed", [
    ("stable", "news", 1), ("stress", "noise", 2), ("level_shift", "news", 3),
    ("level_shift", "noise", 4), ("adversarial", "news", 0)])
def test_theorem1_and_lemma2_every_horizon(sched, gamma, scenario, revision, seed):
    r = run("ra_aci", sched, scenario, revision, seed, gamma)
    dK, K = sched.dK, sched.K
    # Lemma 2
    b = gamma * (dK + 1)
    assert r.alpha.min() >= -b - 1e-12 and r.alpha.max() <= 1 + b + 1e-12
    # Theorem 1 at every horizon S (0-based: targets 0..S-dK matured)
    mK = r.miss[:, K - 1]
    cum = np.cumsum(mK - r.alpha_star)
    for S in range(dK, T - 1 + dK + 1):
        N = min(T, S - dK + 1)
        assert abs(cum[N - 1]) / N <= theorem1_bound(N, gamma, dK) + 1e-12


@pytest.mark.parametrize("sched", SCHEDULES)
@pytest.mark.parametrize("scenario", ["stress", "adversarial"])
def test_baselines_satisfy_their_own_k1_bounds(sched, scenario):
    K = sched.K
    rm = run("aci_mature", sched, scenario)
    assert abs(rm.miss[:, K - 1].mean() - rm.alpha_star) <= theorem1_bound(T, rm.gamma, sched.dK)
    rf = run("aci_first", sched, scenario)
    assert abs(rf.miss[:, 0].mean() - rf.alpha_star) <= theorem1_bound(T, rf.gamma, sched.d1)


@pytest.mark.parametrize("sched", SCHEDULES)
def test_proposition2_identity(sched):
    r = run("aci_first", sched, "adversarial")
    K = sched.K
    mK, m1 = r.miss[:, K - 1], r.miss[:, 0]
    delta = mK.mean() - r.alpha_star - (mK - m1).mean()
    assert abs(delta) <= theorem1_bound(T, r.gamma, sched.d1)
    # adversary makes first-release ACI badly miscover the final vintage (K>1)
    assert mK.mean() > r.alpha_star + 0.2


def test_store_refuses_unreleased_reads():
    sched = ReleaseSchedule((1, 3))
    st = VintageStore(5, sched)
    st.values[:] = 1.0
    st.read(0, 1, now=3)
    with pytest.raises(LookaheadError):
        st.read(0, 1, now=2)
    with pytest.raises(LookaheadError):
        st.read(np.array([0, 2]), np.array([0, 0]), now=2)


@pytest.mark.parametrize("method", [m for m in METHODS if m != "oracle"])
@pytest.mark.parametrize("sched", SCHEDULES)
def test_no_lookahead_by_perturbing_future_labels(method, sched):
    """Changing labels of targets >= t0 must not change intervals issued up to t0 + d1."""
    panel = generate(T, sched, "stress", "news", 5)
    V2 = panel.vintages.copy()
    t0 = 150
    V2[t0:] += 50.0
    f = ar_forecaster(0.0, 0.5)
    a = simulate(method, sched, T, lambda t, *_: panel.vintages[t], forecaster=f)
    b = simulate(method, sched, T, lambda t, *_: V2[t], forecaster=f)
    cut = t0 + sched.d1 + 1
    np.testing.assert_array_equal(a.lo[:cut], b.lo[:cut])
    np.testing.assert_array_equal(a.hi[:cut], b.hi[:cut])
    assert not np.array_equal(a.lo, b.lo)


# ---------- Phase 2b: per-target step sizes, regime groups, buffer score, lower bound ----------
from raoc.events import gamma_schedule  # noqa: E402


@pytest.mark.parametrize("sched", SCHEDULES)
@pytest.mark.parametrize("scenario", ["stress", "level_shift", "adversarial"])
def test_decay_telescoping_and_theorem2(sched, scenario):
    gs = gamma_schedule("decay", 0.05, t0=50, power=0.5)
    panel = None if scenario == "adversarial" else generate(T, sched, scenario, "news", 2)
    lf = adversarial_label_fn(sched.K) if panel is None else panel_label_fn(panel)
    r = simulate("ra_aci", sched, T, lf, gamma=gs, forecaster=ar_forecaster(0.0, 0.5))
    K, dK, d1 = sched.K, sched.dK, sched.d1
    np.testing.assert_allclose(r.increments.sum(axis=1), r.gammas * (r.alpha_star - r.miss[:, K - 1]), atol=1e-12)
    gbar = r.gammas.max()
    assert r.alpha.min() >= -gbar * (dK + 1) - 1e-12 and r.alpha.max() <= 1 + gbar * (dK + 1) + 1e-12
    B = 1 + gbar * (dK + 1) + gbar * (dK - d1)
    cum = np.cumsum(r.miss[:, K - 1] - r.alpha_star)
    for N in range(1, T + 1):
        assert abs(cum[N - 1]) / N <= 2 * B / (N * r.gammas[N - 1]) + 1e-12


@pytest.mark.parametrize("sched", SCHEDULES)
@pytest.mark.parametrize("scenario", ["stress", "level_shift"])
def test_regime_groups_theorem1_per_group(sched, scenario):
    panel = generate(T, sched, scenario, "noise", 4)
    r = simulate("ra_aci", sched, T, panel_label_fn(panel), gamma=0.05, groups="vol",
                 forecaster=ar_forecaster(0.0, 0.5))
    K, dK = sched.K, sched.dK
    assert r.alpha.shape[0] == 2
    assert r.alpha.min() >= -0.05 * (dK + 1) - 1e-12 and r.alpha.max() <= 1 + 0.05 * (dK + 1) + 1e-12
    for g in (0, 1):
        idx = np.flatnonzero(r.group == g)
        if idx.size == 0:
            continue
        cum = np.cumsum(r.miss[idx, K - 1] - r.alpha_star)
        for n in range(1, idx.size + 1):
            assert abs(cum[n - 1]) / n <= theorem1_bound(n, 0.05, dK) + 1e-12


@pytest.mark.parametrize("sched", SCHEDULES)
def test_buffer_method_keeps_guarantee(sched):
    panel = generate(T, sched, "stress", "news", 6)
    r = simulate("ra_aci_buffer", sched, T, panel_label_fn(panel), gamma=0.05,
                 forecaster=ar_forecaster(0.0, 0.5))
    K = sched.K
    np.testing.assert_allclose(r.increments.sum(axis=1), 0.05 * (r.alpha_star - r.miss[:, K - 1]), atol=1e-12)
    assert abs(r.miss[:, K - 1].mean() - r.alpha_star) <= theorem1_bound(T, 0.05, sched.dK)


@pytest.mark.parametrize("K,dK", [(2, 4), (2, 16), (3, 8), (5, 8)])
@pytest.mark.parametrize("gamma", [0.01, 0.05, 0.2])
def test_lower_bound_proposition4(K, dK, gamma):
    """Final-flip adversary: N*gap reaches (1/2)(alpha*/gamma + (1-alpha*)(dK-d1)) at late horizons."""
    sched = ReleaseSchedule.spread(K, dK)
    TT = 3000
    r = simulate("ra_aci", sched, TT, adversarial_label_fn(K, pattern="final_flip"), gamma=gamma)
    a = r.alpha_star
    cum = np.cumsum(r.miss[:, -1] - a)
    target = 0.5 * (a / gamma + (1 - a) * (dK - sched.d1))
    assert np.abs(cum[TT // 2:]).max() >= target


@pytest.mark.parametrize("sched", [ReleaseSchedule.spread(3, 8), ReleaseSchedule.spread(5, 8)])
def test_missing_vintages_keep_telescoping(sched):
    """Missing non-final vintages (incl. first release) still telescope to the mature miss."""
    panel = generate(T, sched, "stress", "news", 9)
    V = panel.vintages.copy()
    rng = np.random.default_rng(0)
    holes = rng.random(V[:, :-1].shape) < 0.15
    V[:, :-1][holes] = np.nan
    r = simulate("ra_aci", sched, T, lambda t, *_: V[t], gamma=0.05,
                 forecaster=ar_forecaster(0.0, 0.5))
    K = sched.K
    np.testing.assert_allclose(r.increments.sum(axis=1), 0.05 * (r.alpha_star - r.miss[:, K - 1]), atol=1e-12)
    assert (r.miss[:, :-1][holes] == -1).all()
    assert abs(r.miss[:, K - 1].mean() - r.alpha_star) <= theorem1_bound(T, 0.05, sched.dK)
