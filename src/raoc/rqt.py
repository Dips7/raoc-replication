"""Revision-aware quantile tracking (RA-QT): the retroactive telescoping update applied to an
online quantile tracker of the interval radius (Angelopoulos, Candès & Tibshirani 2023,
"Conformal PID control", P-part), instead of to ACI's miscoverage level.

Symmetric ("sym"):  interval [yhat - q, yhat + q];   q <- q + eta (err - alpha)
Asymmetric ("asym"): interval [yhat - qL, yhat + qU];  qL <- qL + eta (errL - alpha/2),
                     qU <- qU + eta (errU - alpha/2), errL = 1{y < lo}, errU = 1{y > hi}.

Feedback rules (as in events.simulate): "first", "mature", "ra" (first observed vintage applies
eta (err - a); vintage k applies eta (err_k - err_prev)), "oracle". For "ra", each target's
increments telescope to eta (err^(K) - a). Intervals are never the whole line; q < 0 gives the
empty set. The step is constant: eta = lr * (range of the scores visible at the end of burn-in),
fixed once (predictable), so the deterministic bound in docs/theory.md (Theorem 3) applies.
"""
from __future__ import annotations

from typing import Callable, Optional

import numpy as np

from .events import ReleaseSchedule, SimResult, VintageStore

RULES = {"qt_first": "first", "qt_mature": "mature", "ra_qt": "ra", "qt_oracle": "oracle"}


def simulate_qt(method: str, schedule: ReleaseSchedule, T: int, label_fn: Callable, alpha_star: float = 0.1,
                lr: float = 0.1, burn: int = 50, sides: str = "sym", forecaster: Optional[Callable] = None,
                eta: Optional[float] = None) -> SimResult:
    """Run one quantile-tracking method. `burn`: number of issue times after which eta is fixed
    from the range of visible scores (latest vintages); before that eta = lr * (range so far) or
    lr if no score is visible. Pass `eta` to fix the step directly."""
    rule = RULES[method]
    if sides not in ("sym", "asym"):
        raise ValueError(sides)
    K, lags, d1, dK = schedule.K, np.asarray(schedule.lags), schedule.d1, schedule.dK
    forecaster = forecaster or (lambda t, j, v: 0.0)
    store = VintageStore(T, schedule)
    S = 1 if sides == "sym" else 2
    a_side = alpha_star if S == 1 else alpha_star / 2
    q = np.zeros((S, T + dK + 1))
    yhat, lo, hi = np.zeros(T), np.zeros(T), np.zeros(T)
    miss = np.full((T, K, S), -1, dtype=int)
    inc = np.zeros((T, K, S))
    etas = np.zeros(T)
    last_obs = np.full(T, -1, dtype=int)
    eta_fixed = eta
    for s in range(T + dK):
        if s < T:
            now = s - 1
            j_last = now - d1
            if j_last >= 0:
                k_vis = int(np.searchsorted(lags, now - j_last, side="right") - 1)
                yh = forecaster(s, j_last, float(store.read(j_last, k_vis, now)))
            else:
                yh = forecaster(s, -1, np.nan)
            yhat[s] = yh
            if eta_fixed is None:
                js = np.arange(0, max(0, now - d1 + 1))
                if js.size:
                    kv = np.searchsorted(lags, now - js, side="right") - 1
                    sc = np.abs(yhat[js] - store.read(js, kv, now))
                    sc = sc[np.isfinite(sc)]
                else:
                    sc = np.empty(0)
                e = lr * (sc.max() - sc.min()) if sc.size >= 2 else lr
                if s >= burn and sc.size >= 2:
                    eta_fixed = e
            else:
                e = eta_fixed
            etas[s] = e
            if S == 1:
                lo[s], hi[s] = yh - q[0, s], yh + q[0, s]
            else:
                lo[s], hi[s] = yh - q[0, s], yh + q[1, s]
            store.values[s] = np.asarray(label_fn(s, yh, lo[s], hi[s]), dtype=float)
        tot = np.zeros(S)
        for k in range(K):
            t = s - lags[k]
            if t < 0 or t >= T:
                continue
            y = store.read(t, k, s)
            if not np.isfinite(y):
                continue
            if S == 1:
                m = np.array([int(not (lo[t] <= y <= hi[t]))])
            else:
                m = np.array([int(y < lo[t]), int(y > hi[t])])
            miss[t, k] = m
            prev = last_obs[t]
            last_obs[t] = k
            et = etas[t]
            if rule == "first":
                d = et * (m - a_side) if prev < 0 else np.zeros(S)
            elif rule == "mature":
                d = et * (m - a_side) if k == K - 1 else np.zeros(S)
            elif rule == "ra":
                d = et * (m - a_side) if prev < 0 else et * (m - miss[t, prev])
            else:
                if prev < 0:
                    yK = store.read(t, K - 1, s, allow_future=True)
                    if np.isfinite(yK):
                        mK = (np.array([int(not (lo[t] <= yK <= hi[t]))]) if S == 1
                              else np.array([int(yK < lo[t]), int(yK > hi[t])]))
                        d = et * (mK - a_side)
                    else:
                        d = np.zeros(S)
                else:
                    d = np.zeros(S)
            inc[t, k] = d
            tot += d
        q[:, s + 1] = q[:, s] + tot
    res = SimResult(method, schedule, alpha_star, float(eta_fixed or 0.0), q[0] if S == 1 else q,
                    yhat, lo, hi, store.values.copy(), miss, inc)
    res.etas = etas
    res.sides = sides
    res.alpha_issue = np.full(T, np.nan)
    res.qmax = np.full(T, np.nan)
    return res
