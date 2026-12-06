"""RA quantile tracking (src/raoc/rqt.py): telescoping, K = 1 equivalence, no lookahead and the
deterministic final-vintage bound |avg M^K - a| <= B/(eta N) + (d_K + 1)/N (per side for asym)."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from raoc.events import ReleaseSchedule  # noqa: E402
from raoc.rqt import simulate_qt  # noqa: E402

B = 3.0


def bounded_random(K, seed):
    rng = np.random.default_rng(seed)

    def f(t, yhat, lo, hi):
        base = rng.uniform(-B, B)
        v = [base]
        for _ in range(K - 1):
            v.append(float(np.clip(v[-1] + rng.normal(0, 0.8), -B, B)))
        return np.array(v)
    return f


def bounded_adversary(K):
    """First release inside the interval when possible, final vintage outside (within [-B, B])."""
    def f(t, yhat, lo, hi):
        inside = float(np.clip((lo + hi) / 2, -B, B)) if lo <= hi else 0.0
        if hi < B:
            out = B
        elif lo > -B:
            out = -B
        else:
            out = inside
        return np.array([inside] * (K - 1) + [out])
    return f


@pytest.mark.parametrize("sides", ["sym", "asym"])
@pytest.mark.parametrize("lags", [(1, 2, 4), (2, 3, 5, 8)])
def test_telescoping(sides, lags):
    sch = ReleaseSchedule(lags)
    r = simulate_qt("ra_qt", sch, 400, bounded_random(sch.K, 0), alpha_star=0.1, sides=sides, eta=0.3)
    a = 0.1 if sides == "sym" else 0.05
    total = r.increments.sum(axis=1)                       # (T, S)
    mK = r.miss[:, -1, :]
    np.testing.assert_allclose(total, 0.3 * (mK - a), atol=1e-12)


@pytest.mark.parametrize("sides", ["sym", "asym"])
def test_k1_rules_coincide(sides):
    sch = ReleaseSchedule((2,))
    out = [simulate_qt(m, sch, 300, bounded_random(1, 1), sides=sides, eta=0.2) for m in ("ra_qt", "qt_first", "qt_mature")]
    for r in out[1:]:
        np.testing.assert_allclose(r.lo, out[0].lo)
        np.testing.assert_allclose(r.hi, out[0].hi)


@pytest.mark.parametrize("sides", ["sym", "asym"])
@pytest.mark.parametrize("lags", [(1,), (1, 3), (1, 2, 4, 8), (3, 6, 12)])
@pytest.mark.parametrize("label", ["random", "adversary"])
@pytest.mark.parametrize("eta", [0.05, 0.5])
def test_final_vintage_bound(sides, lags, label, eta):
    sch = ReleaseSchedule(lags)
    N = 600
    fn = bounded_random(sch.K, 3) if label == "random" else bounded_adversary(sch.K)
    r = simulate_qt("ra_qt", sch, N, fn, alpha_star=0.1, sides=sides, eta=eta)
    bound = B / (eta * N) + (sch.dK + 1) / N
    mK = r.miss[:, -1, :]
    a = 0.1 if sides == "sym" else 0.05
    for side in range(mK.shape[1]):
        assert abs(mK[:, side].mean() - a) <= bound + 1e-12
    # radius bounds: sym q in [-eta (d_K+1), B + eta (d_K+1)]; asym: a negative one-sided radius
    # does not force a miss on that side, so the floor is -B - eta (d_K+1). Either way |q| <= B + eta (d_K+1).
    q = np.atleast_2d(r.alpha)
    assert q.max() <= B + eta * (sch.dK + 1) + 1e-9
    floor = -eta * (sch.dK + 1) - (B if sides == "asym" else 0.0)
    assert q.min() >= floor - 1e-9


def test_intervals_never_whole_line():
    sch = ReleaseSchedule((1, 2, 4))
    r = simulate_qt("ra_qt", sch, 300, bounded_adversary(3), eta=0.2)
    assert np.isfinite(r.lo).all() and np.isfinite(r.hi).all()


def test_no_lookahead_in_forecaster():
    """Forecaster only ever sees released vintages (VintageStore raises otherwise)."""
    sch = ReleaseSchedule((1, 3))
    seen = []

    def fc(t, j, v):
        seen.append((t, j))
        return 0.0 if not np.isfinite(v) else v
    simulate_qt("ra_qt", sch, 100, bounded_random(2, 5), forecaster=fc)
    assert all(j == t - 1 - sch.d1 or (j == -1 and t - 1 - sch.d1 < 0) for t, j in seen)


@pytest.mark.parametrize("sides", ["sym", "asym"])
@pytest.mark.parametrize("lags", [(1, 3), (1, 2, 4, 8), (3, 6, 12)])
@pytest.mark.parametrize("label", ["random", "adversary"])
@pytest.mark.parametrize("eta", [0.05, 0.5])
def test_final_vintage_bound_after_burn_in(sides, lags, label, eta):
    """Theorem 3 from a non-zero starting radius: evaluate only targets T0..T0+N-1, as after a
    burn-in. Per side, |avg M^K - a| <= (B + R)/(eta N) + (d_K + 1)/N + d_K/N, where R is the
    largest radius at T0 and the extra d_K/N covers burn-in targets still in flight at T0."""
    sch = ReleaseSchedule(lags)
    T0, N = 150, 600
    fn = bounded_random(sch.K, 7) if label == "random" else bounded_adversary(sch.K)
    r = simulate_qt("ra_qt", sch, T0 + N, fn, alpha_star=0.1, sides=sides, eta=eta)
    q = np.atleast_2d(r.alpha)
    R = float(np.abs(q[:, T0]).max())
    assert R <= B + eta * (sch.dK + 1) + 1e-9          # condition of Theorem 3
    bound = (B + R) / (eta * N) + (2 * sch.dK + 1) / N
    mK = r.miss[T0:, -1, :]
    a = 0.1 if sides == "sym" else 0.05
    for side in range(mK.shape[1]):
        assert abs(mK[:, side].mean() - a) <= bound + 1e-12
