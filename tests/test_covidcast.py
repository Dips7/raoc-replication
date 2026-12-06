"""Protocol v3 Study A data layer: day index, PeriodLagTable fallback, no lookahead in V and in the
forecaster's as-of inputs (including the L1 = 4 -> lag 3 fallback and whole skipped issue days)."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from raoc.realdata import (PeriodLagTable, asof_window, covidcast_panel, day_index,  # noqa: E402
                           index_day)

LAGS = (4, 5, 7, 10, 14, 21, 28, 42, 56)


def fake_rows(d0=20200501, ndays=400, lags=range(3, 57), skip_issue_prob=0.18, lag3_until=None, seed=0):
    """Records whose value encodes their issue day index, so lookahead is detectable: value = issue."""
    rng = np.random.default_rng(seed)
    i0 = day_index(d0)
    issues = np.arange(i0, i0 + ndays + 60)
    skipped = set(issues[rng.random(issues.size) < skip_issue_prob])
    rows = []
    for i in range(i0, i0 + ndays):
        for L in lags:
            iss = i + L
            if iss in skipped or (L == 3 and lag3_until is not None and i > day_index(lag3_until)):
                continue
            rows.append(dict(geo_value="xx", time_value=index_day(i), issue=index_day(iss), lag=L,
                             value=float(iss)))
    return rows, skipped


def test_day_index_roundtrip():
    for d in (20200101, 20200229, 20201231, 20240229, 20260917):
        assert index_day(day_index(d)) == d
    assert day_index(20200102) - day_index(20200101) == 1
    assert day_index(20210301) - day_index(20210228) == 1


def test_issue_lag_mismatch_raises():
    rows = [dict(time_value=20200501, issue=20200506, lag=4, value=1.0)]
    with pytest.raises(ValueError):
        PeriodLagTable(rows)


def test_fallback_picks_largest_lag_leq_L():
    i = 20200501
    rows = [dict(time_value=i, issue=index_day(day_index(i) + L), lag=L, value=float(L)) for L in (3, 5, 10)]
    tab = PeriodLagTable(rows, max_lag=56)
    d = day_index(i)
    assert np.isnan(tab.asof(d, 2))
    assert tab.asof(d, 3) == 3 and tab.asof(d, 4) == 3      # L1 = 4 falls back to lag 3
    assert tab.asof(d, 7) == 5 and tab.asof(d, 56) == 10
    assert np.isnan(tab.asof(d, -1))


def test_vintage_matrix_never_uses_future_issue():
    rows, _ = fake_rows(lag3_until=20201101)
    V, _, days, _ = covidcast_panel(rows, LAGS, 20200601, 20200801, window=30)
    di = np.array([day_index(d) for d in days])
    for k, L in enumerate(LAGS):
        x = V[:, k]
        ok = np.isfinite(x)
        assert ok.any()
        assert (x[ok] <= di[ok] + L).all()          # value == issue index <= day + L


@pytest.mark.parametrize("lag3_until", [None, 20200610])
def test_forecaster_inputs_never_use_issue_after_j_minus_1(lag3_until):
    rows, _ = fake_rows(lag3_until=lag3_until)
    tab = PeriodLagTable(rows, max_lag=56)
    for j in range(day_index(20200520), day_index(20200901)):
        ws, x = asof_window(tab, j, 180)
        ok = np.isfinite(x)
        assert (x[ok] <= j - 1).all(), j               # issue of every input <= j - 1
        assert (ws <= j - 1).all()


def test_l1_falls_back_to_lag3_on_skipped_issue_days_only_when_published():
    rows, skipped = fake_rows(lag3_until=20200701, seed=3)
    V, _, days, _ = covidcast_panel(rows, LAGS, 20200601, 20200801, window=30)
    di = np.array([day_index(d) for d in days])
    first = V[:, 0]
    for n, i in enumerate(di):
        if (i + 4) in skipped:
            if i <= day_index(20200701) and (i + 3) not in skipped:
                assert first[n] == i + 3               # used the lag-3 record
            elif not np.isfinite(first[n]):
                assert (i + 3) in skipped or i > day_index(20200701)
        else:
            assert first[n] == i + 4


def test_panel_shapes_and_forecast_finite():
    rng = np.random.default_rng(1)
    i0 = day_index(20200501)
    rows = []
    for i in range(i0, i0 + 500):
        base = 2 + np.sin(i / 20) + rng.normal(0, .05)
        for L in range(3, 57):
            rows.append(dict(time_value=index_day(i), issue=index_day(i + L), lag=L,
                             value=float(base * (0.8 + 0.2 * min(L, 14) / 14))))
    V, yhat, days, _ = covidcast_panel(rows, LAGS, 20200701, 20201001, window=60)
    assert V.shape == (len(days), len(LAGS))
    assert np.isfinite(yhat).all()
    assert np.isfinite(V[:, -1]).all()
