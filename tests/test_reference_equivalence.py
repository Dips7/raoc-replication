"""Numerical equivalence of our baselines with line-by-line transcriptions of the authors' code.

References (read as text on 4 Dec 2026, not executed):
  * SAOCP: salesforce/online_conformal, online_conformal/saocp.py (_OGD, SAOCP), Apache-2.0.
  * Conformal PID: aangelopoulos/conformal-time-series, core/methods.py,
    quantile_integrator_log_scorecaster with scorecast=False, ahead=1, proportional_lr=True.
  * BOA: R package opera, R/BOA.R (non-C++ branch), all experts awake, w0 = 1/N.
The transcriptions below keep the reference variable names and control flow. Our functions are
driven with K = 1 and lag 0, which is the references' one-step-ahead setting (observe y_t, then
predict y_{t+1}).
"""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from raoc.baselines import _BOA, pid, saocp  # noqa: E402


# ------------------------------------------------------------------ reference transcriptions
def ref_pinball_loss(y, yhat, q):
    return np.maximum(q * (y - yhat), (1 - q) * (yhat - y))


def ref_pinball_loss_grad(y, yhat, q):
    return -q * (y > yhat) + (1 - q) * (y < yhat)


class RefOGD:
    def __init__(self, t, scale, alpha, yhat_0, g=8):
        self.scale = scale
        self.base_lr = scale / np.sqrt(3)
        self.alpha = alpha
        self.yhat = yhat_0
        self.grad_norm = 0
        u = 0
        while t % 2 == 0:
            t /= 2
            u += 1
        self.lifetime = g * 2 ** u
        self.z = 0
        self.wz = 0
        self.s_t = 0

    @property
    def expired(self):
        return self.s_t > self.lifetime

    def loss(self, y):
        return ref_pinball_loss(y, self.yhat, 1 - self.alpha)

    @property
    def w(self):
        return 0 if self.s_t == 0 else self.z / self.s_t * (1 + self.wz)

    def update(self, y, meta_loss):
        w = self.w
        g = np.clip((meta_loss - self.loss(y)) / self.scale / max(self.alpha, 1 - self.alpha), -1 * (w > 0), 1)
        self.z += g
        self.wz += g * w
        self.s_t += 1
        grad = ref_pinball_loss_grad(y, self.yhat, 1 - self.alpha)
        self.grad_norm += grad ** 2
        if self.grad_norm != 0:
            self.yhat = max(0, self.yhat - self.base_lr / np.sqrt(self.grad_norm) * grad)


class RefSAOCP:
    """SAOCP for one horizon; calibration residuals r fix the scale and are replayed."""

    def __init__(self, r, coverage, lifetime=8):
        self.t = 1
        self.coverage = coverage
        self.lifetime = lifetime
        self.experts = {}
        self.scale = np.max(np.abs(r)) * np.sqrt(3)
        self.update(np.asarray(r, float))

    def get_p(self):
        experts = self.experts
        prior = {t: 1 / (t ** 2 * (1 + np.floor(np.log2(t)))) for t in experts.keys()}
        z = sum(prior.values())
        prior = {t: v / z for t, v in prior.items()}
        p = {t: prior[t] * max(0, expert.w) for t, expert in experts.items()}
        sum_p = sum(p.values())
        return {t: v / sum_p for t, v in p.items()} if sum_p > 0 else prior

    def predict(self):
        p = self.get_p()
        delta = sum(p[t] * expert.yhat for t, expert in self.experts.items())
        return -delta, delta

    def create_expert(self, s_hat):
        return RefOGD(self.t, self.scale, 1 - self.coverage, g=self.lifetime, yhat_0=s_hat)

    def update(self, residuals):
        experts = self.experts
        for s in residuals:
            _, s_hat = self.predict()
            [experts.pop(t) for t in [k for k, v in experts.items() if v.expired]]
            experts[self.t] = self.create_expert(s_hat)
            meta_loss = ref_pinball_loss(s, self.predict()[1], self.coverage)
            [expert.update(s, meta_loss) for expert in experts.values()]
            self.t += 1


def ref_mytan(x):
    if x >= np.pi / 2:
        return np.inf
    elif x <= -np.pi / 2:
        return -np.inf
    return np.tan(x)


def ref_saturation_fn_log(x, t, Csat, KI):
    if KI == 0:
        return 0
    return KI * ref_mytan(x * np.log(t + 1) / (Csat * (t + 1)))


def ref_pid(scores, alpha, lr, Csat, KI, T_burnin, ahead=1):
    T_test = scores.shape[0]
    qs = np.zeros(T_test)
    qts = np.zeros(T_test)
    covereds = np.zeros(T_test)
    for t in range(T_test):
        t_lr_min = max(t - T_burnin, 0)
        lr_t = lr * (scores[t_lr_min:t].max() - scores[t_lr_min:t].min()) if t > 0 else lr
        t_pred = t - ahead + 1
        if t_pred < 0:
            continue
        covereds[t] = qs[t] >= scores[t]
        grad = alpha if covereds[t_pred] else -(1 - alpha)
        integrator_arg = (1 - covereds)[:t_pred].sum() - t_pred * alpha
        integrator = ref_saturation_fn_log(integrator_arg, t_pred, Csat, KI)
        if t < T_test - 1:
            qts[t + 1] = qts[t] - lr_t * grad
            qs[t + 1] = qts[t + 1] + integrator
    return qs


def ref_boa(y, experts, tau):
    """opera::BOA, loss.gradient = TRUE, pinball loss, all awake, w0 = 1/N. Returns predictions."""
    T, N = experts.shape
    w0 = np.full(N, 1.0 / N)
    R_reg = np.zeros(N)
    eta = np.ones((T + 1, N))
    V = np.zeros(N)
    B = np.full(N, 2.0 ** -20)
    pred_out = np.zeros(T)
    for t in range(T):
        R_aux = np.log(eta[t]) + np.log(w0) + eta[t] * R_reg
        w = np.exp(R_aux - R_aux.max())
        p = w / w.sum()
        pred = experts[t] @ p
        pred_out[t] = pred
        g = float(y[t] < pred) - tau              # opera pinball gradient at pred
        lpred, lexp = g * pred, g * experts[t]
        r = lpred - lexp
        B = np.maximum(B, np.abs(r))
        B2 = 2.0 ** np.ceil(np.log2(B))
        V = V + r ** 2
        with np.errstate(divide="ignore"):
            eta[t + 1] = np.minimum(1 / B2, np.sqrt(np.log(1 / w0) / V))
        r_reg = 0.5 * (r - eta[t + 1] * r ** 2 + B2 * (eta[t + 1] * r > 0.5))
        R_reg = R_reg + r_reg
    return pred_out


# ------------------------------------------------------------------ tests
def _stream(seed, T=400, shift=True):
    rng = np.random.default_rng(seed)
    e = rng.standard_t(4, T) * np.where(np.arange(T) > T // 2, 3.0 if shift else 1.0, 1.0)
    return e


@pytest.mark.parametrize("seed", [0, 1, 2])
@pytest.mark.parametrize("alpha", [0.1, 0.2])
def test_saocp_matches_reference(seed, alpha):
    y = _stream(seed)
    T, window = y.size, 60
    lo, hi = saocp(y[:, None], (0,), np.zeros(T), alpha, window)
    scores = np.abs(y)
    ref = RefSAOCP(scores[:window], coverage=1 - alpha)
    ours, theirs = [], []
    for t in range(window, T):
        theirs.append(ref.predict()[1])
        ref.update(scores[t:t + 1])
        ours.append(hi[t])
    np.testing.assert_allclose(ours, theirs, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("seed", [0, 1, 2])
@pytest.mark.parametrize("KI", [0.0, 2.0])
def test_pid_matches_reference(seed, KI):
    y = _stream(seed)
    T, alpha, window = y.size, 0.1, 50
    lo, hi = pid(y[:, None], (0,), np.zeros(T), alpha, window, lr=0.1, Csat=5.0, KI=KI, ki_scale=False)
    qs = ref_pid(np.abs(y), alpha, lr=0.1, Csat=5.0, KI=KI, T_burnin=window)
    r = np.where(lo > hi, -1.0, (hi - lo) / 2)          # empty set <=> negative radius in the reference
    for t in range(1, T):
        if qs[t] < 0:
            assert lo[t] > hi[t]
        elif np.isinf(qs[t]):
            assert np.isinf(hi[t])
        else:
            assert r[t] == pytest.approx(qs[t], rel=1e-12, abs=1e-12)


@pytest.mark.parametrize("seed", [0, 1, 2])
@pytest.mark.parametrize("tau", [0.05, 0.95])
def test_boa_matches_opera(seed, tau):
    rng = np.random.default_rng(seed)
    T, N = 300, 30
    y = rng.standard_normal(T).cumsum() * 0.1 + rng.standard_normal(T)
    experts = y[:, None] + rng.normal(0, 1, (T, N)) + np.linspace(-2, 2, N)
    ref = ref_boa(y, experts, tau)
    boa = _BOA(N)
    ours = []
    for t in range(T):
        pred = boa.weights() @ experts[t]
        ours.append(pred)
        boa.update(experts[t], pred, y[t], tau)
    np.testing.assert_allclose(ours, ref, rtol=1e-12, atol=1e-12)
