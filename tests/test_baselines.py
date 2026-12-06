import itertools

import numpy as np
import pytest

from raoc.baselines import BASELINES, _compress, kuang, ot_strip, worst_mass
from raoc.events import ReleaseSchedule, ar_forecaster, simulate
from raoc.synthetic import generate

T = 400


def panel(K=3, dK=4, scenario="stable", revision="noise", seed=1, T=T):
    sched = ReleaseSchedule.spread(K, dK)
    p = generate(T, sched, scenario, revision, seed)
    r = simulate("ra_aci", sched, T, lambda t, *_: p.vintages[t], forecaster=ar_forecaster(0.0, 0.5))
    return p.vintages, sched.lags, r.yhat


def test_worst_mass_matches_brute_force():
    rng = np.random.default_rng(0)
    for _ in range(30):
        e, d = rng.normal(size=5), rng.normal(size=5)
        l, u = sorted(rng.normal(size=2) * 1.5)
        brute = min(np.mean([(l <= e[i] + d[p[i]] <= u) for i in range(5)])
                    for p in itertools.permutations(range(5)))
        assert worst_mass(e, d, l, u) == pytest.approx(brute)


def test_ot_strip_valid_and_not_wider_than_bonferroni():
    rng = np.random.default_rng(1)
    for _ in range(10):
        e, d = rng.normal(size=60), 0.5 * rng.normal(size=60)
        a = 0.1
        l, u = ot_strip(e, d, a, m=30)
        ec, dc = _compress(e, 30), _compress(d, 30)
        assert worst_mass(ec, dc, l, u) >= 1 - a - 1e-12
        bm_l = np.quantile(ec, a / 4, method="lower") + np.quantile(dc, a / 4, method="lower")
        bm_u = np.quantile(ec, 1 - a / 4, method="higher") + np.quantile(dc, 1 - a / 4, method="higher")
        assert u - l <= bm_u - bm_l + 1e-9


def test_kuang_da_equals_static_delayed_conformal():
    V, lags, yhat = panel()
    lo, hi = kuang("da", V, lags, yhat, 0.1)
    r = simulate("aci_mature", ReleaseSchedule(lags), T, lambda t, *_: V[t], gamma=0.0,
                 window=10 ** 6, forecaster=lambda t, j, v: float(yhat[t]))
    np.testing.assert_allclose(lo, r.lo)
    np.testing.assert_allclose(hi, r.hi)


@pytest.mark.parametrize("name", list(BASELINES))
def test_no_lookahead(name):
    V, lags, yhat = panel(T=250)
    t0 = 150
    V2 = V.copy()
    V2[t0:] += 40.0
    a = BASELINES[name](V, lags, yhat, 0.1, 60)
    b = BASELINES[name](V2, lags, yhat, 0.1, 60)
    cut = t0 + lags[0] + 1
    np.testing.assert_array_equal(a[0][:cut], b[0][:cut])
    np.testing.assert_array_equal(a[1][:cut], b[1][:cut])


@pytest.mark.parametrize("name", list(BASELINES))
def test_reasonable_coverage_on_stationary_data(name):
    V, lags, yhat = panel(T=600, seed=3)
    lo, hi = BASELINES[name](V, lags, yhat, 0.1, 100)
    y = V[:, -1]
    ev = slice(150, 600)
    cov = np.mean((lo[ev] <= y[ev]) & (y[ev] <= hi[ev]))
    # worst-case-coupling methods (BM, OT) are conservative by construction
    upper = 1.0 if name in ("kuang_bm", "kuang_ot") else 0.99
    assert 0.80 <= cov <= upper, (name, cov)


def test_missing_vintages_tolerated():
    V, lags, yhat = panel(T=250)
    V = V.copy()
    V[::7, 0] = np.nan
    for name, f in BASELINES.items():
        lo, hi = f(V, lags, yhat, 0.1, 60)
        assert lo.shape == (250,) and not np.isnan(lo[100:]).any(), name
