"""Evaluation metrics for SimResult objects."""
from __future__ import annotations

import numpy as np

from .events import SimResult, theorem1_bound


def width(res: SimResult) -> np.ndarray:
    w = res.hi - res.lo
    return np.where(res.lo > res.hi, 0.0, w)  # empty set has width 0


def interval_score(res: SimResult, y: np.ndarray) -> np.ndarray:
    """Winkler interval score at level alpha* against y (inf for whole-line intervals)."""
    a = res.alpha_star
    lo, hi = res.lo, res.hi
    empty = lo > hi
    w = np.where(empty, 0.0, hi - lo)
    below = np.where(~empty & (y < lo), (2 / a) * (lo - y), 0.0)
    above = np.where(~empty & (y > hi), (2 / a) * (y - hi), 0.0)
    # empty interval: score as a zero-width interval at the forecast
    emp = np.where(empty, (2 / a) * np.abs(y - res.yhat), 0.0)
    return w + below + above + emp


def feedback_deficits(res: SimResult) -> dict:
    """Update-signal shortfall versus an oracle that sees mature labels at first release.

    Evaluated on the issued intervals of this run (signals, not counterfactual trajectories):
      RA-ACI deficit_s   = gamma * sum_{pending} (M^K - M^latest)
      mature-only deficit_s = gamma * sum_{pending} (alpha* - M^K)
    where pending = targets with a first release but no mature release by time s.
    """
    lags = np.asarray(res.schedule.lags)
    T, K = res.miss.shape
    d1, dK = lags[0], lags[-1]
    a = res.alpha_star
    g = getattr(res, "gammas", np.full(T, res.gamma))
    mK = res.miss[:, K - 1]
    ra, mat, times = [], [], []
    for s in range(d1, T + dK - 1):
        ts = np.arange(max(0, s - dK + 1), min(T - 1, s - d1) + 1)
        if ts.size == 0:
            continue
        kv = np.searchsorted(lags, s - ts, side="right") - 1
        m_latest = res.miss[ts, kv]
        ra.append(np.sum(g[ts] * (mK[ts] - m_latest)))
        mat.append(np.sum(g[ts] * (a - mK[ts])))
        times.append(s)
    return {"time": np.array(times), "ra": np.array(ra), "mature": np.array(mat)}


def summarize(res: SimResult, burn_in: int = 50, regime=None, shift_time: int = -1,
              shift_window: int = 20) -> dict:
    T, K = res.miss.shape
    mK, m1 = res.miss[:, K - 1], res.miss[:, 0]
    N = T
    gap = abs(mK.mean() - res.alpha_star)
    ev = slice(burn_in, T)
    w = width(res)[ev]
    finite = np.isfinite(w)
    out = {
        "theorem_gap_all": gap,
        "theorem_bound": theorem1_bound(N, res.gamma, res.schedule.dK),
        "final_coverage": 1 - mK[ev].mean(),
        "first_coverage": 1 - m1[ev].mean(),
        "net_crossing_rate": (mK[ev] - m1[ev]).mean(),
        "abs_crossing_rate": np.abs(mK[ev] - m1[ev]).mean(),
        "frac_whole_line": float((~finite).mean()),
        "frac_empty": float((res.lo[ev] > res.hi[ev]).mean()),
        "median_width": float(np.median(w[finite])) if finite.any() else np.nan,
        "median_interval_score": float(np.median(interval_score(res, res.labels[:, K - 1])[ev])),
        "alpha_min": float(res.alpha.min()),
        "alpha_max": float(res.alpha.max()),
    }
    if regime is not None and np.any(regime[ev] == 1):
        r = regime[ev] == 1
        out["final_coverage_stress"] = 1 - mK[ev][r].mean()
        out["final_coverage_calm"] = 1 - mK[ev][~r].mean()
    if shift_time >= 0:
        win = slice(shift_time, min(T, shift_time + shift_window))
        out["post_shift_excess_miscoverage"] = mK[win].mean() - res.alpha_star
    if hasattr(res, "group"):
        out["frac_group1"] = float(res.group[ev].mean())
    if hasattr(res, "gammas"):
        out["gamma_last"] = float(res.gammas[-1])
    fd = feedback_deficits(res)
    out["mean_abs_deficit_ra"] = float(np.mean(np.abs(fd["ra"])))
    out["mean_abs_deficit_mature"] = float(np.mean(np.abs(fd["mature"])))
    return out
