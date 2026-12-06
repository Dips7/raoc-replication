"""Lag-0 releases (protocol v2, FluView): no lookahead, telescoping and bounds still hold."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from raoc.events import ReleaseSchedule, simulate, theorem1_bound  # noqa: E402
from raoc.rqt import simulate_qt  # noqa: E402
from raoc.synthetic import adversarial_label_fn  # noqa: E402

LAGS = [(0, 1, 2, 3, 4, 6, 8, 12), (0, 3)]


def rnd(K, seed=0):
    rng = np.random.default_rng(seed)
    return lambda t, yh, lo, hi: np.clip(rng.normal(0, 1) + np.cumsum(rng.normal(0, 0.3, K)), -3, 3)


@pytest.mark.parametrize("lags", LAGS)
def test_lag0_forecaster_sees_only_released(lags):
    sch = ReleaseSchedule(lags)
    seen = []

    def fc(t, j, v):
        seen.append((t, j))
        return 0.0
    simulate("ra_aci", sch, 200, rnd(sch.K), forecaster=fc)
    simulate_qt("ra_qt", sch, 200, rnd(sch.K), forecaster=fc)
    # with d1 = 0 the newest visible target at issue t is t - 1 (its lag-0 release came at t - 1)
    assert all(j == t - 1 for t, j in seen if t >= 1)


@pytest.mark.parametrize("lags", LAGS)
def test_lag0_telescoping_and_theorem1(lags):
    sch = ReleaseSchedule(lags)
    N, g = 500, 0.05
    r = simulate("ra_aci", sch, N, adversarial_label_fn(sch.K), alpha_star=0.1, gamma=g)
    np.testing.assert_allclose(r.increments.sum(1), g * (0.1 - r.miss[:, -1]), atol=1e-12)
    assert abs(r.miss[:, -1].mean() - 0.1) <= theorem1_bound(N, g, sch.dK) + 1e-12


@pytest.mark.parametrize("lags", LAGS)
@pytest.mark.parametrize("sides", ["sym", "asym"])
def test_lag0_rqt_theorem3(lags, sides):
    sch = ReleaseSchedule(lags)
    N, eta, B = 500, 0.2, 3.0
    r = simulate_qt("ra_qt", sch, N, rnd(sch.K, 1), sides=sides, eta=eta)
    a = 0.1 if sides == "sym" else 0.05
    for side in range(r.miss.shape[2]):
        assert abs(r.miss[:, -1, side].mean() - a) <= B / (eta * N) + (sch.dK + 1) / N + 1e-12
