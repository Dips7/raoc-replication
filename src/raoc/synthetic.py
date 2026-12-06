"""Synthetic data-generating processes with K-stage revisable labels (plan Section 5).

Mature target Y^K follows an AR(1) around a mean mu_t:
    Y^K_t = mu_t + phi (Y^K_{t-1} - mu_{t-1}) + sigma_t e_t.
Provisional vintages are built in one of two ways:
- news:  Y^(1) = Y^K - n_t and later vintages add independent pieces of n_t,
         so the remaining revision R^(k) is independent of Y^(k) (Mankiw-Shapiro news).
- noise: Y^(k) = Y^K + psi_k v_t with psi_K = 0, so R^(k) is independent of Y^K (noise).
Revision scale is rev_ratio * sigma_t, so revisions grow in the stress regime.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .events import ReleaseSchedule

SCENARIOS = ("stable", "stress", "level_shift", "adversarial")
REVISION_TYPES = ("news", "noise")


@dataclass
class DGPParams:
    phi: float = 0.5
    sigma: float = 1.0
    rev_ratio: float = 0.6          # sd(total revision) / sd(innovation)
    decay: float = 0.5              # share decay across later vintages
    stress_mult: float = 2.5
    p_enter: float = 0.02
    p_stay: float = 0.9
    shift_size: float = 3.0         # in units of sigma
    shift_frac: float = 0.5


@dataclass
class SyntheticPanel:
    vintages: np.ndarray            # (T, K)
    regime: np.ndarray              # (T,) 1 = stress
    shift_time: int                 # -1 if none
    params: DGPParams = field(default_factory=DGPParams)


def _regimes(T, scenario, p, rng):
    reg = np.zeros(T, dtype=int)
    if scenario != "stress":
        return reg
    for t in range(1, T):
        reg[t] = int(rng.random() < (p.p_stay if reg[t - 1] else p.p_enter))
    return reg


def generate(T: int, schedule: ReleaseSchedule, scenario: str, revision: str, seed: int,
             params: DGPParams | None = None) -> SyntheticPanel:
    if scenario not in ("stable", "stress", "level_shift"):
        raise ValueError(f"scenario {scenario!r} has no fixed panel (adversarial is interactive)")
    if revision not in REVISION_TYPES:
        raise ValueError(revision)
    p = params or DGPParams()
    rng = np.random.default_rng(seed)
    K = schedule.K
    reg = _regimes(T, scenario, p, rng)
    sig = p.sigma * np.where(reg == 1, p.stress_mult, 1.0)

    shift_time = int(T * p.shift_frac) if scenario == "level_shift" else -1
    mu = np.zeros(T)
    if shift_time >= 0:
        mu[shift_time:] = p.shift_size * p.sigma

    rev_sd = p.rev_ratio * sig
    news = revision == "news" and K > 1
    if news:
        # The innovation itself is split: a part known at first release plus K-1 news
        # pieces that arrive with later vintages. Total innovation variance stays sig^2,
        # and R^(k) (the pieces still to arrive) is independent of Y^(k).
        w = p.decay ** np.arange(K - 1)
        w = w / w.sum()
        pieces = rng.standard_normal((T, K - 1)) * np.sqrt(w)[None, :] * rev_sd[:, None]
        known = np.sqrt(sig ** 2 - rev_sd ** 2) * rng.standard_normal(T)
        innov = known + pieces.sum(axis=1)
    else:
        innov = sig * rng.standard_normal(T)

    yK = np.zeros(T)
    prev = 0.0
    for t in range(T):
        dev = p.phi * (prev - (mu[t - 1] if t else 0.0)) + innov[t]
        yK[t] = mu[t] + dev
        prev = yK[t]

    V = np.empty((T, K))
    V[:, K - 1] = yK
    if K > 1:
        if news:
            for k in range(K - 1):
                V[:, k] = yK - pieces[:, k:].sum(axis=1)
        else:
            v = rng.standard_normal(T) * rev_sd
            for k in range(K - 1):
                V[:, k] = yK + (p.decay ** k) * v
    return SyntheticPanel(V, reg, shift_time, p)


def panel_label_fn(panel: SyntheticPanel):
    def f(t, yhat, lo, hi):
        return panel.vintages[t]
    return f


def adversarial_label_fn(K: int, gap: float = 1.0, pattern: str = "alternate"):
    """First release inside the interval, final vintage outside.

    pattern="alternate": intermediate vintages alternate outside/inside.
    pattern="final_flip": every non-final vintage inside (used for the lower bound, Prop. 4).

    This is the worst case for first-release calibration and maximises retroactive
    corrections for RA-ACI. Whole-line intervals cannot be missed; empty ones cannot be hit.
    """

    def f(t, yhat, lo, hi):
        if lo > hi:                      # empty set
            return np.full(K, yhat)
        if np.isinf(lo) and np.isinf(hi):  # whole line
            return np.full(K, yhat)
        inside, outside = yhat, hi + gap
        out = np.empty(K)
        for k in range(K):
            if k == K - 1:
                out[k] = outside if K > 1 else (outside if t % 2 else inside)
            else:
                out[k] = inside if (pattern == "final_flip" or k % 2 == 0) else outside
        return out

    return f
