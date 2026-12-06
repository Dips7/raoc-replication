"""Protocol v2 data construction: epiweek arithmetic, lag fallback, no lookahead in forecasts."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from raoc.realdata import LagTable, delphi_panel, epiweek_index, index_epiweek  # noqa: E402


def test_epiweek_roundtrip_and_53_week_years():
    for ew in [200901, 200852, 200853, 201001, 201452, 201453, 201501, 202053, 202101, 202552]:
        assert index_epiweek(epiweek_index(ew)) == ew
    assert epiweek_index(201501) - epiweek_index(201453) == 1      # 2014 has 53 MMWR weeks
    assert epiweek_index(201601) - epiweek_index(201552) == 1      # 2015 has 52


def fake_rows(ews, lags, value=lambda i, L: 10.0 * i + L / 100):
    out = []
    for ew in ews:
        i = epiweek_index(ew)
        for L in lags:
            out.append(dict(epiweek=ew, issue=index_epiweek(i + L), lag=L, wili=value(i, L)))
    return out


def test_lag_fallback_uses_largest_earlier_lag():
    rows = fake_rows([201901], [0, 1, 3])
    t = LagTable(rows)
    i = epiweek_index(201901)
    assert t.asof(i, 2) == t.asof(i, 1)
    assert t.asof(i, 12) == t.asof(i, 3)
    assert np.isnan(LagTable([]).asof(i, 5))


def test_issue_lag_consistency_is_checked():
    with pytest.raises(ValueError):
        LagTable([dict(epiweek=201901, issue=201905, lag=1, wili=1.0)])


def test_forecasts_use_only_issues_before_target():
    """Value encodes the issue week; the forecast input at issue j - 1 must never include an issue > j - 1."""
    ews = [index_epiweek(i) for i in range(epiweek_index(201501), epiweek_index(201701))]
    rows = fake_rows(ews, range(0, 27), value=lambda i, L: float(i + L))   # = issue index
    import raoc.realdata as rd
    seen = []
    orig = rd._ar1step_nan

    def spy(z, *a, **k):
        seen.append(np.exp(z) - 0.1)
        return orig(z, *a, **k)
    rd._ar1step_nan = spy
    try:
        V, yhat, eps, tab = delphi_panel(rows, (0, 1, 2, 3, 4, 6, 8, 12), 201540, 201620, window=30)
    finally:
        rd._ar1step_nan = orig
    first = epiweek_index(201540)
    for n, x in enumerate(seen):
        issue_now = first + n - 1
        assert np.nanmax(x) <= issue_now + 1e-9
    # vintage k of target j carries issue j + lag_k exactly
    for n, row in enumerate(V):
        j = first + n
        np.testing.assert_allclose(row, [j + L for L in (0, 1, 2, 3, 4, 6, 8, 12)])
