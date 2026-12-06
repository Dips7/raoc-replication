"""Real-time vintage panels and real-time point forecasts from OECD STES revisions data.

Clock: one period = one quarter (GDP) or one month (IP). The information set at time s is
the latest OECD edition published in the last month of period s. Vintage k of target t is
the target's growth rate in the edition at time t + d_k. Growth is computed within each
edition (levels are rebased across editions).
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

GROWTH_SCALE = {"Q": 400.0, "M": 100.0}  # annualised q/q % ; m/m %


@dataclass
class EditionData:
    freq: str
    editions: list           # sorted list of pd.Period (monthly)
    growth: dict             # edition Period(M) -> pd.Series of growth indexed by Period(freq)


def load_oecd(path: Path, activity: str | None = None, transform: str = "dlog") -> EditionData:
    """transform: "dlog" = scaled log growth (GROWTH_SCALE); "diff" = first difference (rates)."""
    d = pd.read_csv(path, dtype={"EDITION": str, "TIME_PERIOD": str})
    if activity is not None:
        d = d[d.ACTIVITY == activity]
    if d.ACTIVITY.nunique() != 1 or d.UNIT_MEASURE.nunique() != 1:
        raise ValueError(f"{path.name}: expected one activity/unit, got "
                         f"{d.ACTIVITY.unique()} / {d.UNIT_MEASURE.unique()}")
    freq = d.FREQ.iloc[0]
    d = d.assign(ed=pd.PeriodIndex([f"{e[:4]}-{e[4:]}" for e in d.EDITION], freq="M"),
                 per=pd.PeriodIndex(d.TIME_PERIOD.str.replace("-Q", "Q"), freq=freq))
    growth = {}
    for ed, g in d.groupby("ed"):
        lv = g.set_index("per").OBS_VALUE.astype(float).sort_index()
        if transform == "diff":
            full = lv.reindex(pd.period_range(lv.index.min(), lv.index.max(), freq=freq))
            growth[ed] = full.diff().dropna()
            continue
        lv = lv[lv > 0]
        full = lv.reindex(pd.period_range(lv.index.min(), lv.index.max(), freq=freq))
        growth[ed] = (GROWTH_SCALE[freq] * np.log(full).diff()).dropna()
    return EditionData(freq, sorted(growth), growth)


def period_end_month(p: pd.Period) -> pd.Period:
    return p.asfreq("M", how="end")


def edition_at(ed: EditionData, p: pd.Period):
    """Latest edition published in or before the last month of period p (None if none)."""
    m = period_end_month(p)
    i = np.searchsorted(np.array(ed.editions), m, side="right") - 1
    return ed.editions[i] if i >= 0 else None


def first_release_lags(ed: EditionData, targets: pd.PeriodIndex, max_lag: int = 12) -> pd.Series:
    """For each target, the smallest lag L with the target present in the edition at t + L."""
    out = {}
    for t in targets:
        L = np.nan
        for lag in range(0, max_lag + 1):
            e = edition_at(ed, t + lag)
            if e is not None and t in ed.growth[e].index:
                L = lag
                break
        out[t] = L
    return pd.Series(out)


def choose_d1(lags: pd.Series, share: float = 0.95) -> int:
    """Smallest lag at which at least `share` of targets have a first release."""
    v = lags.dropna().values
    for L in range(0, 25):
        if np.mean(v <= L) >= share:
            return L
    raise ValueError("no lag reaches the availability share")


def vintage_matrix(ed: EditionData, targets: pd.PeriodIndex, lags: tuple) -> np.ndarray:
    V = np.full((len(targets), len(lags)), np.nan)
    for i, t in enumerate(targets):
        for k, d in enumerate(lags):
            e = edition_at(ed, t + d)
            if e is not None:
                V[i, k] = ed.growth[e].get(t, np.nan)
    return V


def _is_stationary(beta: np.ndarray) -> bool:
    p = beta.size - 1
    if p == 0:
        return True
    comp = np.zeros((p, p))
    comp[0, :] = beta[1:]
    if p > 1:
        comp[1:, :-1] = np.eye(p - 1)
    return bool(np.max(np.abs(np.linalg.eigvals(comp))) < 1.0)


def _ar_fit_forecast(y: np.ndarray, h: int, pmax: int = 4, stationary: bool = False) -> float:
    """OLS AR(p), p in 0..pmax chosen by BIC on a common sample; iterate h steps ahead.

    stationary=True (protocol Deviation 1): choose the lowest-BIC model whose fitted AR
    polynomial is stationary; p = 0 (the mean) always qualifies.
    """
    n = y.size
    best = None
    m = n - pmax
    if m < 10:
        return float(np.mean(y)) if n else 0.0
    for p in range(0, pmax + 1):
        Y = y[pmax:]
        X = np.ones((m, 1 + p))
        for j in range(1, p + 1):
            X[:, j] = y[pmax - j:n - j]
        beta, *_ = np.linalg.lstsq(X, Y, rcond=None)
        rss = float(np.sum((Y - X @ beta) ** 2))
        bic = m * np.log(rss / m + 1e-12) + (1 + p) * np.log(m)
        if stationary and not _is_stationary(beta):
            continue
        if best is None or bic < best[0]:
            best = (bic, p, beta)
    _, p, beta = best
    hist = list(y)
    for _ in range(h):
        x = [1.0] + [hist[-j] for j in range(1, p + 1)]
        hist.append(float(np.dot(beta, x)))
    return hist[-1]


def realtime_ar_forecasts(ed: EditionData, targets: pd.PeriodIndex, window: int, pmax: int = 4,
                          stationary: bool = False) -> np.ndarray:
    """Forecast of target t using only the edition available at time t - 1."""
    out = np.full(len(targets), np.nan)
    for i, t in enumerate(targets):
        e = edition_at(ed, t - 1)
        if e is None:
            continue
        g = ed.growth[e]
        g = g[g.index < t]
        if g.empty:
            continue
        h = int((t - g.index[-1]).n)
        out[i] = _ar_fit_forecast(g.values[-window:], h, pmax, stationary)
    return out


# ----------------------------------------------------------------------------- IMF WEO (Tier 2)
WEO_COUNTRIES = ["NPL", "BTN", "BGD", "LKA", "MDV", "JOR", "BHR", "OMN", "QAT", "KWT",
                 "FJI", "MUS", "BRB", "SEN", "CIV"]


def load_weo(raw_dir: Path) -> dict:
    """{edition 'YYYY-MM': {(country, subject): {year: value}}} from data/raw/weo/*.json.gz."""
    import gzip
    import json
    out = {}
    for f in sorted(Path(raw_dir).glob("weo_*.json.gz")):
        d = json.loads(gzip.decompress(f.read_bytes()))
        eds = {}
        for s in d["series"]:
            c, subj = s["code"].split(".")[:2]
            eds[(c, subj)] = {int(p): float(v) for p, v in zip(s["period"], s["value"])
                              if v not in ("NA", None) and np.isfinite(float(v))}
        out[d["edition"]] = eds
    return out


def weo_edition_at(editions, year: int, month: int = 10):
    """Latest edition published on or before year-month (None if none)."""
    key = f"{year:04d}-{month:02d}"
    cands = [e for e in editions if e <= key]
    return max(cands) if cands else None


def weo_lags(ds, n: int, block: int):
    """Uniform release lags for the slot encoding of a pooled annual panel.

    Target (year t, country c) sits in slot block*t + c, c < n <= block/2. With lag
    block*d + n - 1, a vintage released d years after t is visible to every country's
    issue in year t+d+1 and to none in year t+d."""
    if block < 2 * n - 1:
        raise ValueError("block must be >= 2n - 1")
    return tuple(block * d + n - 1 for d in ds)


def weo_panel(weo: dict, subject: str, ds, years, countries=WEO_COUNTRIES, block: int = 30):
    """Slot-encoded pooled panel. Returns (V, yhat, year_of_slot, country_of_slot, lags);
    empty slots have NaN vintages and forecasts."""
    eds = sorted(weo)
    n = len(countries)
    T = block * len(years)
    V = np.full((T, len(ds)), np.nan)
    yhat = np.full(T, np.nan)
    yr = np.full(T, -1)
    ct = np.array([""] * T, dtype=object)
    for i, t in enumerate(years):
        fe = weo_edition_at(eds, t - 1)
        for c_i, c in enumerate(countries):
            s = block * i + c_i
            yr[s], ct[s] = t, c
            if fe is not None:
                yhat[s] = weo[fe].get((c, subject), {}).get(t, np.nan)
            for k, d in enumerate(ds):
                ve = weo_edition_at(eds, t + d)
                if ve is not None and ve >= f"{t + d:04d}-04":   # an edition of year t+d must exist
                    V[s, k] = weo[ve].get((c, subject), {}).get(t, np.nan)
    return V, yhat, yr, ct, weo_lags(ds, n, block)


# ----------------------------------------------------------------------------- Delphi FluView (protocol v2)
def epiweek_start(ew: int):
    """Start date (Sunday) of MMWR epiweek YYYYWW. Week 1 is the Sun-Sat week containing Jan 4."""
    import datetime as dt
    y, w = divmod(int(ew), 100)
    jan4 = dt.date(y, 1, 4)
    w1 = jan4 - dt.timedelta(days=(jan4.weekday() + 1) % 7)   # Sunday on or before Jan 4
    return w1 + dt.timedelta(weeks=w - 1)


def epiweek_index(ew: int) -> int:
    """Consecutive week number (weeks since 1970-01-04, a Sunday)."""
    import datetime as dt
    return (epiweek_start(ew) - dt.date(1970, 1, 4)).days // 7


def index_epiweek(i: int) -> int:
    import datetime as dt
    d = dt.date(1970, 1, 4) + dt.timedelta(weeks=int(i))
    for y in (d.year + 1, d.year, d.year - 1):
        s = epiweek_start(y * 100 + 1)
        if d >= s:
            return y * 100 + (d - s).days // 7 + 1
    raise ValueError(i)


class LagTable:
    """wILI by (epiweek index, lag), with the protocol-v2 fallback: the vintage at lag L is the
    record with the largest available lag <= L (its issue is <= epiweek + L: no lookahead)."""

    def __init__(self, rows, max_lag: int = 26):
        self.max_lag = max_lag
        self.v = {}
        for r in rows:
            if r.get("wili") is None or r["lag"] > max_lag:
                continue
            i = epiweek_index(r["epiweek"])
            if epiweek_index(r["issue"]) - i != r["lag"]:
                raise ValueError(f"issue/lag mismatch in record {r}")
            self.v[(i, int(r["lag"]))] = float(r["wili"])

    def asof(self, i: int, L: int) -> float:
        for l in range(min(L, self.max_lag), -1, -1):
            x = self.v.get((i, l))
            if x is not None:
                return x
        return np.nan


def _ar1step_nan(y: np.ndarray, pmax: int = 4, min_rows: int = 30) -> float:
    """One-step AR(p <= pmax) by BIC with the stationarity guard, on rows where y_t and its pmax
    lags are all finite (common sample). Falls back to the last finite value if there are fewer
    than min_rows complete rows or the chosen model's lags are missing at the origin."""
    n = y.size
    fin = np.isfinite(y)
    last = y[fin][-1] if fin.any() else np.nan
    ok = np.array([t >= pmax and fin[t - pmax:t + 1].all() for t in range(n)])
    rows = np.flatnonzero(ok)
    if rows.size < min_rows:
        return float(last)
    best = None
    m = rows.size
    for p in range(pmax + 1):
        X = np.ones((m, 1 + p))
        for j in range(1, p + 1):
            X[:, j] = y[rows - j]
        Y = y[rows]
        beta, *_ = np.linalg.lstsq(X, Y, rcond=None)
        rss = float(np.sum((Y - X @ beta) ** 2))
        bic = m * np.log(rss / m + 1e-12) + (1 + p) * np.log(m)
        if not _is_stationary(beta):
            continue
        if best is None or bic < best[0]:
            best = (bic, p, beta)
    _, p, beta = best
    x = np.array([1.0] + [y[n - j] for j in range(1, p + 1)])
    if not np.isfinite(x).all():
        return float(last)
    return float(beta @ x)


def delphi_panel(rows, lags, first_ew: int, last_ew: int, window: int = 156, max_lag: int = 26,
                 offset: float = 0.1):
    """Vintage matrix V (T, K) and real-time forecasts yhat (T,) for targets first_ew..last_ew.
    yhat[j] uses only the as-of series at issue j - 1: week i at lag min(j - 1 - i, max_lag)."""
    tab = LagTable(rows, max_lag)
    i0, i1 = epiweek_index(first_ew), epiweek_index(last_ew)
    idx = np.arange(i0, i1 + 1)
    V = np.array([[tab.asof(i, L) for L in lags] for i in idx])
    yhat = np.full(idx.size, np.nan)
    for n, j in enumerate(idx):
        now = j - 1
        ws = np.arange(now - window + 1, now + 1)
        x = np.array([tab.asof(i, min(now - i, max_lag)) for i in ws])
        z = np.log(np.maximum(x, 0) + offset)
        f = _ar1step_nan(z)
        yhat[n] = np.exp(f) - offset if np.isfinite(f) else np.nan
    eps = np.array([index_epiweek(i) for i in idx])
    return V, yhat, eps, tab


# ----------------------------------------------------------------------------- daily vintages (protocol v3)
def day_index(d: int) -> int:
    """Days since 1970-01-01 for a YYYYMMDD integer."""
    import datetime as dt
    d = int(d)
    return (dt.date(d // 10000, d // 100 % 100, d % 100) - dt.date(1970, 1, 1)).days


def index_day(i: int) -> int:
    import datetime as dt
    x = dt.date(1970, 1, 1) + dt.timedelta(days=int(i))
    return x.year * 10000 + x.month * 100 + x.day


class PeriodLagTable:
    """Dense (period x lag) table with the fallback rule of protocols v2/v3: the vintage of period i
    at lag L is the record with the largest available lag <= L (its issue is <= i + L: no lookahead).

    rows: dicts with keys period_key, 'issue', 'lag', value_key. period_fn maps the raw period and
    issue codes to consecutive integers (e.g. day_index). Every record must satisfy
    period_fn(issue) - period_fn(period) == lag, otherwise ValueError.
    """

    def __init__(self, rows, period_fn=day_index, period_key="time_value", value_key="value",
                 max_lag: int = 56):
        recs = []
        for r in rows:
            v = r.get(value_key)
            if v is None or int(r["lag"]) > max_lag:
                continue
            i = period_fn(r[period_key])
            if period_fn(r["issue"]) - i != int(r["lag"]):
                raise ValueError(f"issue/lag mismatch in record {r}")
            recs.append((i, int(r["lag"]), float(v)))
        if not recs:
            raise ValueError("no records")
        self.max_lag = max_lag
        self.i0 = min(r[0] for r in recs)
        self.i1 = max(r[0] for r in recs)
        D = np.full((self.i1 - self.i0 + 1, max_lag + 1), np.nan)
        for i, L, v in recs:
            D[i - self.i0, L] = v
        self.raw = D
        F = D.copy()                       # forward fill along lag: F[i, L] = latest record with lag <= L
        for L in range(1, max_lag + 1):
            miss = np.isnan(F[:, L])
            F[miss, L] = F[miss, L - 1]
        self.F = F

    def asof(self, i, L):
        """Vintage of period(s) i at lag(s) L (vectorised; NaN outside the table or for L < 0)."""
        i = np.asarray(i)
        L = np.asarray(L)
        ok = (i >= self.i0) & (i <= self.i1) & (L >= 0)
        out = np.full(np.broadcast(i, L).shape, np.nan)
        ii = np.clip(i - self.i0, 0, self.F.shape[0] - 1)
        LL = np.clip(L, 0, self.max_lag)
        val = self.F[ii, LL]
        out[...] = np.where(ok, val, np.nan)
        return out if out.shape else float(out)


def asof_window(tab: PeriodLagTable, j: int, window: int):
    """As-of series visible at issue j - 1: periods j - window .. j - 1, each at lag min(j - 1 - i, max_lag).
    Returns (periods, values)."""
    now = j - 1
    ws = np.arange(now - window + 1, now + 1)
    return ws, tab.asof(ws, np.minimum(now - ws, tab.max_lag))


def covidcast_panel(rows, lags, first_day: int, last_day: int, window: int = 180, pmax: int = 7,
                    offset: float = 0.01, max_lag: int = 56):
    """Protocol v3 Study A. Vintage matrix V (T, K) for days first_day..last_day (YYYYMMDD) at the
    schedule lags (fallback rule), and real-time one-step forecasts yhat from the as-of series at
    issue j - 1 (AR(p <= pmax) by BIC on log(max(x, 0) + offset))."""
    tab = PeriodLagTable(rows, day_index, "time_value", "value", max_lag)
    idx = np.arange(day_index(first_day), day_index(last_day) + 1)
    V = tab.asof(idx[:, None], np.asarray(lags)[None, :])
    yhat = np.full(idx.size, np.nan)
    for n, j in enumerate(idx):
        _, x = asof_window(tab, j, window)
        z = np.log(np.maximum(x, 0) + offset)
        f = _ar1step_nan(z, pmax=pmax)
        yhat[n] = np.exp(f) - offset if np.isfinite(f) else np.nan
    days = np.array([index_day(i) for i in idx])
    return V, yhat, days, tab
