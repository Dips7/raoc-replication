"""Protocol v3 Study B: semi-synthetic dose-response on FluView (mechanism test). One pass; refuses to overwrite.

Truth y = v2 FluView lag-26 values (11 regions). Injected vintages at the v2 schedule lags (0,1,2,3,4,6,8,12):
  v^(k) = y * (1 - s * b_k * u_t) + e_t^(k),  b_k = (K-1-k)/(K-1) (k = 0..K-1),  u_t ~ U(0.5, 1.5),
  e_t^(k) ~ N(0, (0.02 y)^2) for k < K-1, and the mature vintage v^(K-1) = y exactly.
Common random numbers: u and the standard-normal noise are drawn once per (region, seed) and reused for every s.
Seeds 20261204 + r (r = 2..21; r = 0, 1 were used in the pre-freeze smoke test and are excluded); rng = default_rng([seed, region_index]).
Usage: ~/.venvs/raoc/bin/python -I scripts/run_dose_response.py --output artifacts/runs/dose_v3_YYYYMMDD
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import importlib.util
import json
import platform
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from raoc.baselines import BASELINES  # noqa: E402
from raoc.events import ReleaseSchedule, simulate  # noqa: E402
from raoc.realdata import LagTable, _ar1step_nan, epiweek_index, index_epiweek  # noqa: E402
from raoc.rqt import simulate_qt  # noqa: E402

_s = importlib.util.spec_from_file_location("ro", ROOT / "scripts/run_oecd.py")
RO = importlib.util.module_from_spec(_s)
_s.loader.exec_module(RO)
_s2 = importlib.util.spec_from_file_location("ad", ROOT / "scripts/analyze_delphi.py")
AD = importlib.util.module_from_spec(_s2)
_s2.loader.exec_module(AD)

REGIONS = ["nat"] + [f"hhs{i}" for i in range(1, 11)]
LAGS = (0, 1, 2, 3, 4, 6, 8, 12)
K = len(LAGS)
FIRST, LAST = 201001, 202540
W = 156
A = 0.10
S_GRID = (0.0, 0.1, 0.2, 0.35, 0.5)
N_SEEDS = 20
R0 = 2                       # first confirmatory seed index (protocol v3 Amendment 1, item 1)
SEED0 = 20261204
OFFSET = 0.1
B_K = np.array([(K - 1 - k) / (K - 1) for k in range(K)])


def truth(reg):
    rows = json.loads(gzip.decompress((ROOT / f"data/raw/delphi/fluview_{reg}.json.gz").read_bytes()))
    tab = LagTable(rows, 26)
    i0, i1 = epiweek_index(FIRST) - W, epiweek_index(LAST)
    idx = np.arange(i0, i1 + 1)
    return idx, np.array([tab.asof(i, 26) for i in idx])


def draws(n, region_index, r):
    rng = np.random.default_rng([SEED0 + r, region_index])
    return rng.uniform(0.5, 1.5, n), rng.standard_normal((n, K - 1))


def vintages(y, s, u, z):
    """(n, K) vintage matrix; last column == y exactly."""
    V = np.empty((y.size, K))
    V[:, :K - 1] = y[:, None] * (1 - s * B_K[None, :K - 1] * u[:, None]) + 0.02 * y[:, None] * z
    V[:, K - 1] = y
    return V


AGE_K = np.array([max(k for k in range(K) if LAGS[k] <= a) for a in range(LAGS[-1] + 1)])


def forecasts(Vall, n_targets):
    """yhat for the last n_targets rows of Vall; as-of at issue j-1 uses, for week i of age a = j-1-i,
    the schedule vintage with the largest lag <= a (mature/y for a >= 12)."""
    n = Vall.shape[0]
    out = np.full(n_targets, np.nan)
    for t in range(n_targets):
        j = n - n_targets + t
        ws = np.arange(max(0, j - W), j)
        age = np.minimum(j - 1 - ws, LAGS[-1])
        x = Vall[ws, AGE_K[age]]
        f = _ar1step_nan(np.log(np.maximum(x, 0) + OFFSET))
        out[t] = np.exp(f) - OFFSET if np.isfinite(f) else np.nan
    return out


def cell_metrics(lo, hi, yhat, V, eps, t_eval):
    y, yf = V[:, -1], V[:, 0]
    with np.errstate(invalid="ignore"):
        mK = np.where(np.isfinite(y), (~((lo <= y) & (y <= hi))).astype(float), np.nan)
        m1 = np.where(np.isfinite(yf), (~((lo <= yf) & (yf <= hi))).astype(float), np.nan)
        whole = np.isinf(lo) & np.isinf(hi)
        isc = (hi - lo) + (2 / A) * np.maximum(lo - y, 0) + (2 / A) * np.maximum(y - hi, 0)
    ev = t_eval & np.isfinite(mK)
    ep = AD.episodes(eps).values
    exc = [np.nanmean(mK[(ep == e) & ev]) - A for e in pd.unique(ep[pd.notna(ep)]) if ((ep == e) & ev).sum() >= 5]
    cov = 1 - np.nanmean(mK[ev])
    return dict(cov=cov, absdev=abs(cov - (1 - A)), first_cov=1 - np.nanmean(m1[ev]), whole=whole[ev].mean(),
                IS=np.nanmean(np.where(whole, np.nan, isc)[ev]), episode_excess=float(np.mean(exc)), n_eval=int(ev.sum()))


def one_task(args):
    reg, r = args
    ri = REGIONS.index(reg)
    idx, y = truth(reg)
    nT = epiweek_index(LAST) - epiweek_index(FIRST) + 1
    eps = np.array([index_epiweek(i) for i in idx[-nT:]])
    u, z = draws(y.size, ri, r)
    sch = ReleaseSchedule(LAGS)
    t_eval = np.arange(nT) >= W
    rows, timing = [], []
    for s in S_GRID:
        Vall = vintages(y, s, u, z)
        t0 = time.time()
        yhat = forecasts(Vall, nT)                         # once per (region, seed, s); shared by all methods
        timing.append(dict(region=reg, seed=r, s=s, method="forecaster", sec=time.time() - t0))
        V = Vall[-nT:]
        lab = lambda t, *_: V[t]  # noqa: E731
        fc = lambda t, j, v: float(yhat[t])  # noqa: E731
        for m in ("qt_first", "qt_mature", "ra_qt", "qt_oracle", "aci_first", "aci_mature", "ra_aci", "oracle",
                  "kuang_ot"):
            t0 = time.time()
            extra = {}
            if m.startswith(("qt_", "ra_qt")):
                res = simulate_qt(m, sch, nT, lab, alpha_star=A, lr=0.1, burn=W, sides="asym", forecaster=fc)
                lo, hi, name = res.lo, res.hi, f"{m}_asym"
                if m == "ra_qt":
                    ev = t_eval & np.isfinite(V[:, -1])
                    eta = float(res.etas[t_eval].max())
                    Bsc = float(np.nanmax(np.abs(V[ev, -1] - yhat[ev])))
                    N = int(ev.sum())
                    extra = dict(eta=eta, B=Bsc, thm3_bound_total=2 * (Bsc / (eta * N) + (LAGS[-1] + 1) / N))
            elif m == "kuang_ot":
                lo, hi = BASELINES[m](V, LAGS, yhat, A, W)
                name = m
            else:
                res = simulate(m, sch, nT, lab, alpha_star=A, gamma=0.02, window=W, forecaster=fc)
                lo, hi, name = res.lo, res.hi, m
            met = cell_metrics(lo, hi, yhat, V, eps, t_eval)
            timing.append(dict(region=reg, seed=r, s=s, method=name, sec=time.time() - t0))
            rows.append(dict(region=reg, seed=r, s=s, method=name, **met, **extra))
    return pd.DataFrame(rows), pd.DataFrame(timing)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--regions", default=",".join(REGIONS))
    ap.add_argument("--seeds", type=int, default=N_SEEDS)
    ap.add_argument("--r0", type=int, default=R0)
    args = ap.parse_args()
    out = ROOT / args.output
    if out.exists():
        sys.exit(f"refusing to overwrite existing run directory {out}")
    out.mkdir(parents=True)
    tasks = [(g, r) for g in args.regions.split(",") for r in range(args.r0, args.r0 + args.seeds)]
    t0 = time.time()
    with Pool(args.workers) as pool:
        res = pool.map(one_task, tasks)
    pd.concat([a for a, _ in res]).to_csv(out / "cells.csv.gz", index=False)
    pd.concat([b for _, b in res]).to_csv(out / "timing.csv", index=False)
    h = hashlib.sha256()
    for f in sorted((ROOT / "src").rglob("*.py")) + [Path(__file__)]:
        h.update(f.read_bytes())
    raw = json.loads((ROOT / "data/raw/delphi/manifest.json").read_text())
    (out / "manifest.json").write_text(json.dumps({
        "created_unix": time.time(), "elapsed_sec": round(time.time() - t0, 1),
        "protocol_v3_sha256": hashlib.sha256((ROOT / "docs/protocol_v3.md").read_bytes()).hexdigest(),
        "source_sha256": h.hexdigest(), "raw_data": {k: v["sha256_uncompressed"] for k, v in raw["files"].items()},
        "regions": args.regions.split(","), "seeds": args.seeds, "r0": args.r0, "s_grid": S_GRID, "lags": LAGS,
        "python": sys.version, "numpy": np.__version__, "pandas": pd.__version__,
        "platform": platform.platform()}, indent=2))
    print(f"done in {time.time() - t0:.1f}s -> {out}")


if __name__ == "__main__":
    main()
