"""Event-time simulator for online conformal intervals with revisable labels.

Indexing is 0-based: target t is issued at time t; vintage k (0..K-1) of target t is
released at time t + lags[k]. The adaptive level used to issue target t is alpha[t].
Events released at time s change alpha[s+1] (same timing as docs/theory.md).

Information rule (enforced by VintageStore): when issuing target t, the forecaster and
the calibration scores may read only vintages released at time <= t - 1. When
processing events at time s, the update may read only vintages released at time <= s.
The infeasible ``oracle`` update rule is the single, explicit exception.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Optional

import numpy as np

UPDATE_RULES = ("first", "mature", "ra", "oracle")
SCORE_POLICIES = ("first", "latest", "mature", "oracle", "buffer")

# name -> (update rule, score-label policy)
METHODS = {
    "aci_first": ("first", "first"),     # naive: calibrate on first releases only
    "aci_mature": ("mature", "mature"),  # correct target, waits d_K for feedback
    "ra_aci": ("ra", "latest"),          # proposed: every release + retroactive corrections
    "oracle": ("oracle", "oracle"),      # infeasible: mature value known at first release
    "ra_aci_buffer": ("ra", "buffer"),   # RA-ACI with revision-buffered scores
}


@dataclass(frozen=True)
class ReleaseSchedule:
    lags: tuple

    def __post_init__(self):
        lags = tuple(int(x) for x in self.lags)
        # lag 0 = released at the end of the target's own period (e.g. FluView issue = epiweek);
        # it is usable from the next issue on (reads require release <= now = s - 1).
        if len(lags) == 0 or lags[0] < 0 or any(b <= a for a, b in zip(lags, lags[1:])):
            raise ValueError(f"lags must be strictly increasing integers >= 0, got {lags}")
        object.__setattr__(self, "lags", lags)

    @property
    def K(self) -> int:
        return len(self.lags)

    @property
    def d1(self) -> int:
        return self.lags[0]

    @property
    def dK(self) -> int:
        return self.lags[-1]

    @staticmethod
    def spread(K: int, dK: int) -> "ReleaseSchedule":
        """K lags from 1 to dK, as evenly spaced as integers allow."""
        if dK < K:
            raise ValueError(f"need dK >= K for distinct integer lags (K={K}, dK={dK})")
        if K == 1:
            return ReleaseSchedule((dK,))
        lags = [1]
        for k in range(1, K):
            target = 1 + round(k * (dK - 1) / (K - 1))
            lags.append(max(target, lags[-1] + 1))
        if lags[-1] != dK:
            raise ValueError(f"could not spread K={K} lags to dK={dK}: {lags}")
        return ReleaseSchedule(tuple(lags))


class LookaheadError(AssertionError):
    pass


class VintageStore:
    """Holds the (T, K) vintage matrix and refuses reads of unreleased vintages."""

    def __init__(self, T: int, schedule: ReleaseSchedule):
        self.values = np.full((T, schedule.K), np.nan)
        self.lags = np.asarray(schedule.lags)
        self.n_checked_reads = 0

    def read(self, t, k, now, allow_future: bool = False):
        t = np.asarray(t)
        k = np.asarray(k)
        if not allow_future:
            release = t + self.lags[k]
            if np.any(release > now):
                raise LookaheadError(f"read of unreleased vintage at time {now}")
            self.n_checked_reads += int(np.size(t))
        return self.values[t, k]


def conformal_radius(scores: np.ndarray, alpha: float) -> float:
    """Split-conformal radius with the ACI endpoint convention.

    alpha >= 1 -> -inf (empty set); alpha <= 0 or no scores -> +inf (whole line).
    """
    if alpha >= 1.0:
        return -np.inf
    n = scores.size
    if alpha <= 0.0 or n == 0:
        return np.inf
    r = int(np.ceil((1.0 - alpha) * (n + 1)))
    if r > n:
        return np.inf
    return float(np.partition(scores, r - 1)[r - 1])


@dataclass
class SimResult:
    method: str
    schedule: ReleaseSchedule
    alpha_star: float
    gamma: float
    alpha: np.ndarray        # length T + dK + 1; alpha[t] issues target t
    yhat: np.ndarray         # (T,)
    lo: np.ndarray           # (T,)  +inf if empty
    hi: np.ndarray           # (T,)  -inf if empty
    labels: np.ndarray       # (T, K)
    miss: np.ndarray         # (T, K) int
    increments: np.ndarray   # (T, K) increment applied by event (t, k)


ForecastFn = Callable[[int, np.ndarray, np.ndarray], float]
LabelFn = Callable[[int, float, float, float], np.ndarray]


def ar_forecaster(c: float, phi: float) -> ForecastFn:
    """Real-time AR(1) forecast from the latest visible vintage of the most recent target."""

    def f(t, last_target, last_value):
        if last_target < 0:
            return c
        return c + phi ** (t - last_target) * (last_value - c)

    return f


def gamma_schedule(kind: str = "constant", gamma0: float = 0.05, t0: float = 50.0,
                   power: float = 0.5) -> Callable[[int], float]:
    """Per-target step size gamma_t (fixed at issue time, non-increasing in t).

    constant: gamma0.  decay: gamma0 * (1 + t / t0) ** (-power)  (Theorem 2 in docs/theory.md).
    """
    if kind == "constant":
        return lambda t: gamma0
    if kind == "decay":
        return lambda t: gamma0 * (1.0 + t / t0) ** (-power)
    raise ValueError(kind)


def simulate(
    method: str,
    schedule: ReleaseSchedule,
    T: int,
    label_fn: LabelFn,
    alpha_star: float = 0.1,
    gamma=0.05,
    window: int = 100,
    forecaster: Optional[ForecastFn] = None,
    groups: Optional[str] = None,
    vol_ratio: float = 1.5,
    vol_recent: int = 4,
    cap_whole: bool = False,
) -> SimResult:
    """Run one method. ``label_fn(t, yhat, lo, hi)`` returns the K vintages of target t.

    Labels are generated at issue time (an adversary may look at the interval) but are
    only readable once released.

    gamma: float, or callable t -> gamma_t. Every increment caused by target t uses gamma_t,
           which keeps the per-target telescoping identity exact.
    groups: None (one alpha state) or "vol": a separate alpha state for a high-volatility
           group, assigned at issue time from visible information only (mean of the last
           ``vol_recent`` calibration scores > vol_ratio * median score in the window).
    cap_whole: diagnostic variant (not in the protocol). A whole-line interval is replaced by
           yhat +/- (largest calibration score). Feedback then counts misses of that finite set,
           so the deterministic bound of Theorem 1 is no longer guaranteed.
    """
    rule, policy = METHODS[method]
    K, lags, d1, dK = schedule.K, np.asarray(schedule.lags), schedule.d1, schedule.dK
    forecaster = forecaster or (lambda t, j, v: 0.0)
    gfun = gamma if callable(gamma) else (lambda t, g=float(gamma): g)
    gam = np.array([gfun(t) for t in range(T)], dtype=float)
    store = VintageStore(T, schedule)
    G = 2 if groups == "vol" else 1
    if groups not in (None, "vol"):
        raise ValueError(groups)

    alpha = np.empty((G, T + dK + 1))
    alpha[:, 0] = alpha_star
    alpha_issue = np.zeros(T)
    group = np.zeros(T, dtype=int)
    yhat = np.zeros(T)
    lo = np.zeros(T)
    hi = np.zeros(T)
    miss = np.full((T, K), -1, dtype=int)
    inc = np.zeros((T, K))
    qmax = np.full(T, np.nan)
    last_obs = np.full(T, -1, dtype=int)   # index of last observed vintage per target

    score_lag = dK if policy == "mature" else d1

    for s in range(T + dK):
        if s < T:
            now = s - 1  # issue uses information released strictly before s
            j_last = now - d1
            if j_last >= 0:
                k_vis = int(np.searchsorted(lags, now - j_last, side="right") - 1)
                yh = forecaster(s, j_last, float(store.read(j_last, k_vis, now)))
            else:
                yh = forecaster(s, -1, np.nan)
            j_max = now - score_lag
            if j_max >= 0:
                js = np.arange(max(0, j_max - window + 1), j_max + 1)
                if policy == "first":
                    scores = np.abs(yhat[js] - store.read(js, np.zeros_like(js), now))
                elif policy == "mature":
                    scores = np.abs(yhat[js] - store.read(js, np.full_like(js, K - 1), now))
                elif policy == "latest":
                    kv = np.searchsorted(lags, now - js, side="right") - 1
                    scores = np.abs(yhat[js] - store.read(js, kv, now))
                elif policy == "buffer":
                    scores = _buffer_scores(store, yhat, js, lags, now, K, window)
                else:  # oracle
                    labs = store.read(js, np.full_like(js, K - 1), now, allow_future=True)
                    scores = np.abs(yhat[js] - labs)
            else:
                scores = np.empty(0)
            scores = scores[np.isfinite(scores)]  # missing vintages (real data) are dropped
            qmax[s] = scores.max() if scores.size else np.nan
            g = 0
            if G == 2 and scores.size >= 20:
                g = int(scores[-vol_recent:].mean() > vol_ratio * np.median(scores))
            group[s] = g
            a_s = alpha[g, s]
            alpha_issue[s] = a_s
            q = conformal_radius(scores, a_s)
            if cap_whole and q == np.inf and scores.size:
                q = float(scores.max())
            yhat[s] = yh
            if q == -np.inf:
                lo[s], hi[s] = np.inf, -np.inf
            else:
                lo[s], hi[s] = yh - q, yh + q
            store.values[s] = np.asarray(label_fn(s, yh, lo[s], hi[s]), dtype=float)

        total = np.zeros(G)
        for k in range(K):
            t = s - lags[k]
            if t < 0 or t >= T:
                continue
            y = store.read(t, k, s)
            if not np.isfinite(y):  # missing vintage: no event
                continue
            m = int(not (lo[t] <= y <= hi[t]))
            miss[t, k] = m
            prev = last_obs[t]       # -1 => this is the first observed vintage
            last_obs[t] = k
            gt = gam[t]
            if rule == "first":
                d = gt * (alpha_star - m) if prev < 0 else 0.0
            elif rule == "mature":
                d = gt * (alpha_star - m) if k == K - 1 else 0.0
            elif rule == "ra":
                d = gt * (alpha_star - m) if prev < 0 else -gt * (m - miss[t, prev])
            else:  # oracle: mature label used at first-observed-release time
                if prev < 0:
                    yK = store.read(t, K - 1, s, allow_future=True)
                    d = (gt * (alpha_star - int(not (lo[t] <= yK <= hi[t])))
                         if np.isfinite(yK) else 0.0)
                else:
                    d = 0.0
            inc[t, k] = d
            total[group[t]] += d
        alpha[:, s + 1] = alpha[:, s] + total

    res = SimResult(method, schedule, alpha_star, float(gam[0]),
                    alpha[0] if G == 1 else alpha, yhat, lo, hi,
                    store.values.copy(), miss, inc)
    res.gammas = gam
    res.group = group
    res.alpha_issue = alpha_issue
    res.qmax = qmax
    return res


def _buffer_scores(store, yhat, js, lags, now, K, window, min_matured: int = 10):
    """Revision-buffered scores (S-buffer).

    For a calibration target whose latest visible vintage is k < K, the unknown mature value
    is replaced by Y^(k) + m_k with an added variance v_k, where m_k and v_k are the mean and
    variance of the remaining revision R^(k) = Y^K - Y^(k) over recently matured targets:
        score = sqrt((yhat - Y^(k) - m_k)^2 + v_k).
    Matured targets use the plain absolute residual.
    """
    kv = np.searchsorted(lags, now - js, side="right") - 1
    labs = store.read(js, kv, now)
    res = yhat[js] - labs
    out = np.abs(res)
    mj_max = now - lags[-1]
    if mj_max < 0:
        return out
    mj = np.arange(max(0, mj_max - window + 1), mj_max + 1)
    if mj.size < min_matured:
        return out
    yK = store.read(mj, np.full_like(mj, K - 1), now)
    for k in np.unique(kv):
        if k == K - 1:
            continue
        R = yK - store.read(mj, np.full_like(mj, k), now)
        sel = kv == k
        out[sel] = np.sqrt((res[sel] - R.mean()) ** 2 + R.var())
    return out


def theorem1_bound(N: int, gamma: float, dK: int) -> float:
    """Right-hand side of Theorem 1 (docs/theory.md)."""
    return 1.0 / (gamma * N) + (2 * dK + 1) / N
