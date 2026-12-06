"""Protocol v3 Study B generator: mature == y exactly, revision mean grows with s, common random numbers,
determinism, forecaster as-of never uses a vintage before its lag, and the within-group permutation test."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))


def _load(name, path):
    s = importlib.util.spec_from_file_location(name, ROOT / path)
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


DR = _load("dr", "scripts/run_dose_response.py")
AZ = _load("az", "scripts/analyze_dose_response.py")


def test_mature_equals_truth_and_first_vintage_noise_only_at_s0():
    y = np.linspace(0.5, 8, 400)
    u, z = DR.draws(y.size, 0, 0)
    for s in DR.S_GRID:
        V = DR.vintages(y, s, u, z)
        assert np.array_equal(V[:, -1], y)
    V0 = DR.vintages(y, 0.0, u, z)
    rel = (V0[:, 0] - y) / y
    assert abs(rel.mean()) < 0.005 and 0.015 < rel.std() < 0.025


def test_revision_mean_grows_with_s():
    y = np.full(2000, 3.0)
    u, z = DR.draws(y.size, 1, 2)
    means = [np.mean((y - DR.vintages(y, s, u, z)[:, 0]) / y) for s in DR.S_GRID]
    assert all(b > a for a, b in zip(means, means[1:]))
    assert abs(means[-1] - 0.5) < 0.03          # E[s * b_0 * u] = s for b_0 = 1, E[u] = 1


def test_b_k_decays_from_one_to_zero():
    assert DR.B_K[0] == 1 and DR.B_K[-1] == 0 and np.all(np.diff(DR.B_K) < 0)


def test_common_random_numbers_and_determinism():
    a = DR.draws(300, 3, 5)
    b = DR.draws(300, 3, 5)
    c = DR.draws(300, 3, 6)
    assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])
    assert not np.array_equal(a[0], c[0])


def test_forecaster_asof_uses_only_released_vintages():
    """Encode each vintage's issue time in its value; the as-of value of week i at issue j-1 must have issue <= j-1."""
    n = 400
    Vall = np.empty((n, DR.K))
    for i in range(n):
        for k, L in enumerate(DR.LAGS):
            Vall[i, k] = i + L                  # 'issue' of vintage k of week i
    j = 300
    ws = np.arange(j - DR.W, j)
    age = np.minimum(j - 1 - ws, DR.LAGS[-1])
    x = Vall[ws, DR.AGE_K[age]]
    assert (x <= j - 1).all()
    assert (x[ws <= j - 1 - 12] == ws[ws <= j - 1 - 12] + 12).all()   # old weeks use the mature vintage


@pytest.mark.parametrize("effect", [0.0, 1.0])
def test_permutation_test_size_and_power(effect):
    rng = np.random.default_rng(0)
    groups = np.repeat(np.arange(60), 5)
    s = np.tile(np.array([0, .1, .2, .35, .5]), 60)
    d = effect * s + rng.normal(0, 0.1, s.size)
    rho, p, n = AZ.spearman_perm(s, d, groups.astype(str), perms=999)
    if effect == 0:
        assert p > 0.01
    else:
        assert rho > 0.5 and p < 0.01
