"""Tier 2 (WEO) slot encoding and no-lookahead checks (protocol Amendment 2)."""
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from raoc.events import ReleaseSchedule, simulate  # noqa: E402
from raoc.realdata import weo_edition_at, weo_lags, weo_panel  # noqa: E402


@pytest.mark.parametrize("ds", [(1, 2), (1, 2, 3)])
@pytest.mark.parametrize("n,block", [(15, 30), (3, 6), (4, 7)])
def test_slot_visibility_is_year_based(ds, n, block):
    """Vintage k of (t, c) is visible at issue of (t', c') iff t' >= t + d_k + 1, for all c, c'."""
    lags = weo_lags(ds, n, block)
    for k, d in enumerate(ds):
        for dt in range(0, d + 3):
            for c in range(n):
                for c2 in range(n):
                    release = block * 0 + c + lags[k]
                    issue_now = block * dt + c2 - 1
                    assert (release <= issue_now) == (dt >= d + 1), (d, dt, c, c2)


def test_slot_encoding_rejects_small_block():
    with pytest.raises(ValueError):
        weo_lags((1, 2), 15, 28)


def _fake_weo():
    eds = [f"{y}-{m}" for y in range(2008, 2026) for m in ("04", "10") if f"{y}-{m}" not in ("2011-10", "2025-10")]
    weo = {}
    for e in eds:
        ey = int(e[:4]) + (0.5 if e.endswith("10") else 0.0)
        # value encodes the edition time so the test can see which edition was used
        weo[e] = {("AAA", "X"): {y: ey for y in range(1980, int(e[:4]) + 6)},
                  ("BBB", "X"): {y: 1000 + ey for y in range(1980, int(e[:4]) + 6)}}
    return weo


def test_weo_panel_uses_correct_editions():
    weo = _fake_weo()
    years = list(range(2009, 2023))
    V, yhat, yr, ct, lags = weo_panel(weo, "X", (1, 2), years, countries=["AAA", "BBB"], block=4)
    for s in range(len(yr)):
        if yr[s] < 0:
            assert np.isnan(yhat[s]) and np.isnan(V[s]).all()
            continue
        t, off = yr[s], (1000 if ct[s] == "BBB" else 0)
        # forecast from the edition in force in October t-1 (April 2011 when October 2011 is missing)
        exp_fc = (t - 1 + 0.5) if t - 1 != 2011 else 2011.0
        assert yhat[s] - off == exp_fc
        assert yhat[s] - off <= t - 1 + 0.5          # never later than October t-1
        for k, d in enumerate((1, 2)):
            exp = (t + d + 0.5) if t + d != 2011 else 2011.0
            assert V[s, k] - off == exp


def test_weo_simulation_has_no_lookahead():
    weo = _fake_weo()
    V, yhat, yr, ct, lags = weo_panel(weo, "X", (1, 2), list(range(2009, 2023)), countries=["AAA", "BBB"], block=4)
    # the VintageStore raises LookaheadError on any read of an unreleased vintage
    r = simulate("ra_aci", ReleaseSchedule(lags), len(yr), lambda t, *_: V[t], alpha_star=0.1, gamma=0.02,
                 window=20, forecaster=lambda t, j, v: float(yhat[t]))
    assert np.isfinite(r.alpha).all()


def test_edition_at_handles_missing_october():
    eds = ["2011-04", "2012-04", "2012-10"]
    assert weo_edition_at(eds, 2011) == "2011-04"
    assert weo_edition_at(eds, 2012) == "2012-10"
    assert weo_edition_at(eds, 2010) is None
