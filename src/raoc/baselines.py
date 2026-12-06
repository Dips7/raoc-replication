"""Baselines for real-time evaluation with revisable labels.

All functions take a vintage panel and return intervals issued in real time:
    V      (T, K) vintages; NaN = missing. Vintage k of target t is released at t + lags[k].
    lags   release lags d_1 < ... < d_K
    yhat   (T,) point forecasts (known at issue time)
and return (lo, hi) arrays of length T. Interval t uses only values released at time <= t - 1.
Whole line: (-inf, +inf). Empty: (+inf, -inf).

Kuang (2026, arXiv:2607.05882) batch methods -- static level, expanding windows:
    kuang_da   absolute mature-vintage errors        ("direct late absolute")
    kuang_ds   signed mature-vintage errors          ("direct late signed")
    kuang_ra   absolute latest-available-vintage errors ("revision-aware", mixed vintages)
    kuang_bm   Bonferroni-Makarov: early-error interval + revision interval, alpha split in two
    kuang_ot   shortest strip whose worst-case mass over couplings of the two empirical
               marginals (early errors, revisions) is >= 1 - alpha (exact for quantile-compressed
               marginals, via an assignment problem)
Online CP on mature labels (feedback arrives d_K periods after issue):
    agaci      Zaffran et al. (2022): ACI experts over their 30-value gamma grid, lower/upper
               bounds aggregated separately by BOA with pinball loss (gradient trick)
    saocp      Bhatnagar et al. (2023): SF-OGD experts with lifetimes g*2^v2(t), coin-betting
               meta weights (follows salesforce/online_conformal saocp.py)
    pid        Angelopoulos et al. (2023): quantile tracking with range-scaled learning rate plus
               log-saturated integrator, no scorecaster (follows quantile_integrator_log)
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import linear_sum_assignment

from .events import conformal_radius

WHOLE = (-np.inf, np.inf)
EMPTY = (np.inf, -np.inf)


# ----------------------------------------------------------------------------- helpers
class Panel:
    def __init__(self, V, lags, yhat):
        self.V = np.asarray(V, float)
        self.lags = np.asarray(lags, int)
        self.yhat = np.asarray(yhat, float)
        self.T, self.K = self.V.shape
        fin = np.isfinite(self.V)
        self.k_first = np.where(fin.any(1), np.argmax(fin, 1), -1)
        self.first_val = np.array([self.V[t, k] if k >= 0 else np.nan for t, k in enumerate(self.k_first)])
        self.first_time = np.array([t + self.lags[k] if k >= 0 else np.iinfo(int).max
                                    for t, k in enumerate(self.k_first)])
        self.mature_val = self.V[:, -1]
        self.mature_time = np.where(np.isfinite(self.mature_val), np.arange(self.T) + self.lags[-1],
                                    np.iinfo(int).max)

    def mature_idx(self, now):
        return np.flatnonzero(self.mature_time <= now)

    def first_idx(self, now):
        return np.flatnonzero(self.first_time <= now)

    def latest_vals(self, idx, now):
        out = np.full(idx.size, np.nan)
        for i, j in enumerate(idx):
            for k in range(self.K - 1, -1, -1):
                if j + self.lags[k] <= now and np.isfinite(self.V[j, k]):
                    out[i] = self.V[j, k]
                    break
        return out


def _q_lower(x, p):
    """Empirical quantile, 'lower' order statistic convention (conservative for lower tails)."""
    return float(np.quantile(x, min(max(p, 0.0), 1.0), method="lower"))


def _q_upper(x, p):
    return float(np.quantile(x, min(max(p, 0.0), 1.0), method="higher"))


def _signed_interval(err, alpha):
    """Conformal-rank interval for signed errors at miss level alpha (alpha/2 per tail)."""
    n = err.size
    if n == 0:
        return WHOLE
    s = np.sort(err)
    r_hi = int(np.ceil((1 - alpha / 2) * (n + 1)))
    r_lo = int(np.floor((alpha / 2) * (n + 1)))
    lo = s[r_lo - 1] if r_lo >= 1 else -np.inf
    hi = s[r_hi - 1] if r_hi <= n else np.inf
    return lo, hi


# ----------------------------------------------------------------------------- Kuang (2026)
def kuang(method, V, lags, yhat, alpha):
    P = Panel(V, lags, yhat)
    lo = np.full(P.T, -np.inf)
    hi = np.full(P.T, np.inf)
    for t in range(P.T):
        now = t - 1
        if method in ("da", "ds"):
            j = P.mature_idx(now)
            e = P.mature_val[j] - P.yhat[j]
            e = e[np.isfinite(e)]
            if method == "da":
                q = conformal_radius(np.abs(e), alpha)
                a, b = (-q, q) if q != -np.inf else EMPTY
            else:
                a, b = _signed_interval(e, alpha)
        elif method == "ra":
            j = P.first_idx(now)
            e = P.latest_vals(j, now) - P.yhat[j]
            e = e[np.isfinite(e)]
            q = conformal_radius(np.abs(e), alpha)
            a, b = (-q, q) if q != -np.inf else EMPTY
        elif method in ("bm", "ot"):
            jf = P.first_idx(now)
            e = P.first_val[jf] - P.yhat[jf]
            e = e[np.isfinite(e)]
            jm = P.mature_idx(now)
            d = P.mature_val[jm] - P.first_val[jm]
            d = d[np.isfinite(d)]
            if e.size < 5 or d.size < 5:
                a, b = WHOLE
            elif method == "bm":
                a = _q_lower(e, alpha / 4) + _q_lower(d, alpha / 4)
                b = _q_upper(e, 1 - alpha / 4) + _q_upper(d, 1 - alpha / 4)
            else:
                a, b = ot_strip(e, d, alpha)
        else:
            raise ValueError(method)
        lo[t], hi[t] = P.yhat[t] + a, P.yhat[t] + b
    return lo, hi


def _compress(x, m):
    """m equally weighted quantile points of x (exact copy if x.size <= m)."""
    x = np.sort(x)
    if x.size <= m:
        return x
    p = (np.arange(m) + 0.5) / m
    return np.quantile(x, p, method="inverted_cdf")


def worst_mass(e, d, l, u):
    """Minimum over couplings of uniform marginals (equal size) of P(l <= e + d <= u)."""
    inside = ((e[:, None] + d[None, :]) >= l) & ((e[:, None] + d[None, :]) <= u)
    r, c = linear_sum_assignment(inside.astype(float))
    return inside[r, c].sum() / e.size


def ot_strip(e, d, alpha, m: int = 30, n_left: int = 25):
    """Shortest [l, u] with worst-case coupling mass >= 1 - alpha (Kuang 2026, Prop 3.3, Cor 3.2).

    Marginals are compressed to m equally weighted quantile points so couplings are
    permutations and the worst case is an assignment problem. Endpoints are searched over
    pairwise sums (Cor 3.2): n_left candidate left endpoints, bisection for the right one.
    """
    m = min(m, e.size, d.size)
    e, d = _compress(e, m), _compress(d, m)
    sums = np.unique(e[:, None] + d[None, :])
    lefts = sums[np.unique(np.linspace(0, sums.size // 2, n_left).astype(int))]
    best = (np.inf, -np.inf, np.inf)
    for l in lefts:
        cand = sums[sums >= l]
        if worst_mass(e, d, l, cand[-1]) < 1 - alpha:
            continue
        lo_i, hi_i = 0, cand.size - 1
        while lo_i < hi_i:
            mid = (lo_i + hi_i) // 2
            if worst_mass(e, d, l, cand[mid]) >= 1 - alpha:
                hi_i = mid
            else:
                lo_i = mid + 1
        u = cand[hi_i]
        if u - l < best[2]:
            best = (l, u, u - l)
    if not np.isfinite(best[2]):
        return WHOLE
    return best[0], best[1]


# ----------------------------------------------------------------------------- online CP (mature labels)
def _mature_events(P):
    """Mature releases grouped by release time: dict time -> list of targets."""
    ev = {}
    for j in range(P.T):
        if np.isfinite(P.mature_val[j]) and np.isfinite(P.yhat[j]):
            ev.setdefault(int(P.mature_time[j]), []).append(j)
    return ev


AGACI_GAMMAS = np.array([0, 5e-6, 5e-5] + [i * 1e-4 for i in range(1, 10)]
                        + [i * 1e-3 for i in range(1, 10)] + [i * 1e-2 for i in range(1, 10)])


def agaci(V, lags, yhat, alpha, window, gammas=AGACI_GAMMAS):
    """AgACI: ACI experts (delayed, mature labels) aggregated by BOA per bound.

    Infinite expert bounds are replaced by yhat -/+ 2 * max(window scores) (Zaffran et al.
    replace them by fixed constants in data units; a scale-aware value is used here).
    """
    P = Panel(V, lags, yhat)
    G = gammas.size
    a_exp = np.full(G, alpha)
    ev = _mature_events(P)
    lo = np.full(P.T, -np.inf)
    hi = np.full(P.T, np.inf)
    xl = np.zeros((P.T, G))
    xh = np.zeros((P.T, G))
    boa = {"lo": _BOA(G), "hi": _BOA(G)}
    for s in range(P.T + int(P.lags[-1]) + 1):
        if s < P.T:
            now = s - 1
            j = P.mature_idx(now)[-window:]
            sc = np.abs(P.mature_val[j] - P.yhat[j])
            sc = sc[np.isfinite(sc)]
            big = 2 * sc.max() if sc.size else np.nan
            for g in range(G):
                q = conformal_radius(sc, a_exp[g])
                if q == -np.inf:
                    xl[s, g] = xh[s, g] = P.yhat[s]
                elif not np.isfinite(q):
                    xl[s, g], xh[s, g] = (P.yhat[s] - big, P.yhat[s] + big) if sc.size else (-np.inf, np.inf)
                else:
                    xl[s, g], xh[s, g] = P.yhat[s] - q, P.yhat[s] + q
            if sc.size:
                lo[s] = boa["lo"].weights() @ xl[s]
                hi[s] = boa["hi"].weights() @ xh[s]
        for j in ev.get(s, []):
            y = P.mature_val[j]
            if not (np.isfinite(lo[j]) and np.isfinite(hi[j])):
                for g in range(G):  # experts still learn while the aggregate is undefined
                    err = float(not (xl[j, g] <= y <= xh[j, g])) if np.isfinite(xl[j, g]) else 0.0
                    a_exp[g] += gammas[g] * (alpha - err)
                continue
            for g in range(G):
                err = float(not (xl[j, g] <= y <= xh[j, g]))
                a_exp[g] += gammas[g] * (alpha - err)
            boa["lo"].update(xl[j], lo[j], y, alpha / 2)
            boa["hi"].update(xh[j], hi[j], y, 1 - alpha / 2)
    return lo, hi


class _BOA:
    """Bernstein Online Aggregation, a line-by-line port of opera::BOA (R package opera,
    R/BOA.R, non-C++ branch) with all experts awake, prior w0 = 1/N (opera::mixture default)
    and the gradient trick for the pinball loss."""

    def __init__(self, n):
        self.n = n
        self.w0 = np.full(n, 1.0 / n)
        self.R_reg = np.zeros(n)
        self.V = np.zeros(n)
        self.B = np.full(n, 2.0 ** -20)
        self.eta = np.ones(n)

    def weights(self):
        aux = np.log(self.eta) + np.log(self.w0) + self.eta * self.R_reg
        w = np.exp(aux - aux.max())
        return w / w.sum()

    def update(self, x, xhat, y, tau):
        grad = float(y < xhat) - tau           # pinball gradient at the aggregate prediction
        r = grad * xhat - grad * x               # lpred - lexp with loss.gradient = TRUE
        self.B = np.maximum(self.B, np.abs(r))
        B2 = 2.0 ** np.ceil(np.log2(self.B))
        self.V += r ** 2
        with np.errstate(divide="ignore"):
            self.eta = np.minimum(1 / B2, np.sqrt(np.log(1 / self.w0) / self.V))
        self.R_reg += 0.5 * (r - self.eta * r ** 2 + B2 * (self.eta * r > 0.5))


def _pinball(y, yhat, q):
    return max(q * (y - yhat), (1 - q) * (yhat - y))


def _pinball_grad(y, yhat, q):
    return -q * (y > yhat) + (1 - q) * (y < yhat)


class _SAOCPExpert:
    def __init__(self, t, scale, alpha, yhat0, g):
        self.scale, self.base_lr, self.alpha = scale, scale / np.sqrt(3), alpha
        self.yhat, self.grad_norm = yhat0, 0.0
        u, tt = 0, t
        while tt % 2 == 0:
            tt //= 2
            u += 1
        self.lifetime = g * 2 ** u
        self.s_t, self.z, self.wz = 0, 0.0, 0.0

    @property
    def expired(self):
        return self.s_t > self.lifetime

    @property
    def w(self):
        return 0.0 if self.s_t == 0 else self.z / self.s_t * (1 + self.wz)

    def update(self, y, meta_loss):
        w = self.w
        g = (meta_loss - _pinball(y, self.yhat, 1 - self.alpha)) / self.scale / max(self.alpha, 1 - self.alpha)
        g = float(np.clip(g, -1.0 * (w > 0), 1.0))
        self.z += g
        self.wz += g * w
        self.s_t += 1
        grad = _pinball_grad(y, self.yhat, 1 - self.alpha)
        self.grad_norm += grad ** 2
        if self.grad_norm != 0:
            self.yhat = max(0.0, self.yhat - self.base_lr / np.sqrt(self.grad_norm) * grad)


class _SAOCP:
    """Arithmetic follows the reference exactly (Python sums in dict order; expert alpha =
    1 - coverage): a new expert starts at the aggregate, so its first loss difference is 0 in
    exact arithmetic and its sign under rounding decides the coin-betting clip."""

    def __init__(self, alpha, scale, g=8):
        self.coverage = 1 - alpha
        self.alpha, self.scale, self.g = 1 - self.coverage, scale, g
        self.t = 1
        self.experts = {}

    def predict(self):
        experts = self.experts
        prior = {t: 1 / (t ** 2 * (1 + np.floor(np.log2(t)))) for t in experts.keys()}
        z = sum(prior.values())
        prior = {t: v / z for t, v in prior.items()}
        p = {t: prior[t] * max(0, e.w) for t, e in experts.items()}
        sp = sum(p.values())
        p = {t: v / sp for t, v in p.items()} if sp > 0 else prior
        return float(sum(p[t] * e.yhat for t, e in experts.items()))

    def update(self, s):
        s_hat = self.predict()
        self.experts = {k: e for k, e in self.experts.items() if not e.expired}
        self.experts[self.t] = _SAOCPExpert(self.t, self.scale, self.alpha, s_hat, self.g)
        meta_loss = _pinball(s, self.predict(), self.coverage)
        for e in self.experts.values():
            e.update(s, meta_loss)
        self.t += 1


def saocp(V, lags, yhat, alpha, window, g: int = 8, n_cal: int | None = None):
    """SAOCP on mature-label scores. The first n_cal mature scores are the calibration set: they
    fix scale = sqrt(3) * max and are replayed through the learner, as in the authors' code.
    n_cal = max(10, window - d_K) is the number of mature scores available when evaluation starts
    (target `window`), so the method is live from the first evaluated target. Intervals are the
    whole line until calibration is complete."""
    if n_cal is None:
        n_cal = min(window, max(10, window - int(lags[-1])))
    P = Panel(V, lags, yhat)
    ev = _mature_events(P)
    lo = np.full(P.T, -np.inf)
    hi = np.full(P.T, np.inf)
    calib, model = [], None
    for s in range(P.T + int(P.lags[-1]) + 1):
        if s < P.T and model is not None:
            q = model.predict()
            lo[s], hi[s] = P.yhat[s] - q, P.yhat[s] + q
        for j in ev.get(s, []):
            sc = abs(P.mature_val[j] - P.yhat[j])
            if model is None:
                calib.append(sc)
                if len(calib) >= n_cal:
                    model = _SAOCP(alpha, float(np.max(calib)) * np.sqrt(3), g)
                    for c in calib:
                        model.update(c)
            else:
                model.update(sc)
    return lo, hi


def pid(V, lags, yhat, alpha, window, lr: float = 0.1, Csat: float = 5.0, KI: float = 10.0,
        ki_scale: bool = True):
    """Conformal PID without scorecaster (quantile_integrator_log), on delayed mature labels.

    q_{n+1} = q_n - lr_n * (alpha if covered else -(1 - alpha)), lr_n = lr * range(last `window`
    scores); radius = q + KI' * tan(x log(n+1) / (Csat (n+1))) with x = misses - n alpha, where n
    counts feedback events (tan saturates to +-inf beyond +-pi/2). lr=0.1, Csat=5, KI=10 follow
    the authors' 'stationary' configuration. The authors' KI is in data units; here
    KI' = KI * mean(first `window` scores) so the integrator scales with the series.
    """
    P = Panel(V, lags, yhat)
    ev = _mature_events(P)
    lo = np.full(P.T, -np.inf)
    hi = np.full(P.T, np.inf)
    q, n, misses, hist = 0.0, 0, 0, []
    n_prev, misses_prev = 0, 0   # counts before the newest event (reference integrator indexing)
    KI_eff = None
    for s in range(P.T + int(P.lags[-1]) + 1):
        if s < P.T:
            x = misses_prev - n_prev * alpha
            arg = x * math.log(n_prev + 1) / (Csat * (n_prev + 1))
            if not ki_scale:
                kie = KI
            elif KI_eff is not None:
                kie = KI_eff
            else:
                kie = KI * float(np.mean(hist)) if hist else 0.0
            integ = 0.0 if KI == 0 else (np.inf if arg >= np.pi / 2 else -np.inf if arg <= -np.pi / 2
                                         else kie * math.tan(arg))
            r = q + integ
            if r == np.inf:
                lo[s], hi[s] = WHOLE
            elif r < 0:
                lo[s], hi[s] = EMPTY
            else:
                lo[s], hi[s] = P.yhat[s] - r, P.yhat[s] + r
        for j in ev.get(s, []):
            sc = abs(P.mature_val[j] - P.yhat[j])
            covered = bool(lo[j] <= P.mature_val[j] <= hi[j])
            recent = np.array(hist[-window:]) if hist else np.array([sc])
            lr_t = lr * (recent.max() - recent.min()) if hist else lr
            q = q - lr_t * (alpha if covered else -(1 - alpha))
            n_prev, misses_prev = n, misses
            misses += int(not covered)
            n += 1
            hist.append(sc)
            if KI_eff is None and len(hist) >= window:
                KI_eff = KI * float(np.mean(hist[:window]))
    return lo, hi


BASELINES = {
    "kuang_da": lambda V, lags, yhat, a, w: kuang("da", V, lags, yhat, a),
    "kuang_ds": lambda V, lags, yhat, a, w: kuang("ds", V, lags, yhat, a),
    "kuang_ra": lambda V, lags, yhat, a, w: kuang("ra", V, lags, yhat, a),
    "kuang_bm": lambda V, lags, yhat, a, w: kuang("bm", V, lags, yhat, a),
    "kuang_ot": lambda V, lags, yhat, a, w: kuang("ot", V, lags, yhat, a),
    "agaci": lambda V, lags, yhat, a, w: agaci(V, lags, yhat, a, w),
    "saocp": lambda V, lags, yhat, a, w: saocp(V, lags, yhat, a, w),
    "pid": lambda V, lags, yhat, a, w: pid(V, lags, yhat, a, w),
}
