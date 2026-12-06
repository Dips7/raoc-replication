"""OECD G7 real-time evaluation (protocol.md, Amendment 1).

Usage:
    ~/.venvs/raoc/bin/python scripts/run_oecd.py --output artifacts/runs/oecd_YYYYMMDD
Writes per-target results (targets.csv.gz), per-run summaries (runs.csv), the vintage
panels (panels/), and a manifest. Refuses to overwrite an existing directory.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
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
from raoc.realdata import (choose_d1, first_release_lags, load_oecd,  # noqa: E402
                           realtime_ar_forecasts, vintage_matrix)

G7 = ["CAN", "FRA", "DEU", "ITA", "JPN", "GBR", "USA"]
# Amendment 1, item 3 (availability-based d_1); asserted against the data below.
D1 = {("gdp", a): (2 if a in ("ITA", "JPN") else 1) for a in G7}
D1.update({("ip", a): (4 if a == "CAN" else 3) for a in G7})
CFG = {"gdp": dict(freq="Q", K=5, K_sens=9, window=40, activity=None, ep="2020Q1", ep_len=8),
       "ip": dict(freq="M", K=13, K_sens=25, window=120, activity="BTE", ep="2020-01", ep_len=24)}
VARIANTS = {"aci_first": ("aci_first", None), "aci_mature": ("aci_mature", None),
            "ra_aci": ("ra_aci", None), "oracle": ("oracle", None),
            "ra_aci_buffer": ("ra_aci_buffer", None), "ra_aci_regime": ("ra_aci", "vol")}
STEPS = ["const_0.02", "const_0.01", "const_0.05", "decay_0.05"]
ALPHAS = [0.10, 0.20]
SPANS = ["primary", "long"]


def build_panel(series, area):
    c = CFG[series]
    ed = load_oecd(ROOT / "data/raw/oecd" / f"{series}_{area}.csv.gz", c["activity"])
    first_ed = ed.editions[0].asfreq(c["freq"], how="end")
    last_ed = ed.editions[-1].asfreq(c["freq"], how="end")
    probe = pd.period_range(first_ed, last_ed - 14, freq=c["freq"])
    d1 = choose_d1(first_release_lags(ed, probe))
    assert d1 == D1[(series, area)], (series, area, d1)
    out = {}
    for span in SPANS:
        K = c["K"] if span == "primary" else c["K_sens"]
        lags = tuple(d1 + k for k in range(K))
        targets = pd.period_range(first_ed - d1, last_ed - lags[-1], freq=c["freq"])
        V = vintage_matrix(ed, targets, lags)
        out[span] = (targets, lags, V)
    targets = out["primary"][0]
    yhat_all = realtime_ar_forecasts(ed, out["long"][0].union(targets), c["window"],
                                     stationary=(ARGS.forecaster == "ar_bic_stationary"))
    idx = out["long"][0].union(targets)
    fc = pd.Series(yhat_all, index=idx)
    return {span: (t, lags, V, fc.reindex(t).values) for span, (t, lags, V) in out.items()}, d1


def gamma_fn(step, burn):
    kind, g0 = step.split("_")
    g0 = float(g0)
    if kind == "const":
        return g0
    return lambda t: g0 * (1.0 + max(0, t - burn) / 50.0) ** -0.5


def generic_qmax(V, lags, yhat, window):
    """Largest |latest visible vintage - forecast| over the last `window` targets (surrogate
    half-width for whole-line intervals in the interval score)."""
    T, K = V.shape
    out = np.full(T, np.nan)
    for t in range(T):
        now = t - 1
        js = np.arange(max(0, now - lags[0] - window + 1), now - lags[0] + 1)
        if js.size == 0:
            continue
        vals = []
        for jj in js:
            for k in range(K - 1, -1, -1):
                if jj + lags[k] <= now and np.isfinite(V[jj, k]):
                    vals.append(abs(V[jj, k] - yhat[jj]))
                    break
        out[t] = max(vals) if vals else np.nan
    return out


def evaluate(lo, hi, yhat, qmax, V, targets, a, c, alpha_issue=None):
    T, K = V.shape
    burn = c["window"]

    def miss(y):
        with np.errstate(invalid="ignore"):
            m = (~((lo <= y) & (y <= hi))).astype(float)
        m[~np.isfinite(y)] = np.nan
        return m

    y = V[:, K - 1]
    yf = np.array([V[t, int(np.argmax(np.isfinite(V[t])))] if np.isfinite(V[t]).any() else np.nan
                   for t in range(T)])
    mK, first_obs = miss(y), miss(yf)
    whole = np.isinf(lo) & np.isinf(hi) & (lo < hi)
    empty = lo > hi
    los = np.where(whole, yhat - qmax, lo)
    his = np.where(whole, yhat + qmax, hi)
    with np.errstate(invalid="ignore"):
        width = np.where(empty, 0.0, his - los)
        below = np.where(~empty & (y < los), (2 / a) * (los - y), 0.0)
        above = np.where(~empty & (y > his), (2 / a) * (y - his), 0.0)
        emp = np.where(empty, (2 / a) * np.abs(y - yhat), 0.0)
        isc = width + below + above + emp
    ev = np.arange(T) >= burn
    ok = ev & np.isfinite(mK)
    ep = pd.Period(c["ep"], c["freq"])
    epi = np.flatnonzero((targets >= ep) & (targets < ep + c["ep_len"]))
    excess = np.nanmean(mK[epi]) - a if epi.size else np.nan
    roll = pd.Series(mK).rolling(8, min_periods=8).mean()
    rec = np.nan
    if epi.size:
        after = [t for t in range(epi[0], T) if np.isfinite(roll[t]) and abs(roll[t] - a) <= 0.10
                 and t >= epi[0] + 7]
        rec = (after[0] - epi[0] - 7) if after else np.nan
    row = dict(T=T, K=K, n_eval=int(ok.sum()), eval_start=str(targets[burn]), eval_end=str(targets[-1]),
               final_coverage=1 - np.nanmean(mK[ok]), first_coverage=1 - np.nanmean(first_obs[ok]),
               net_crossing=np.nanmean(mK[ok] - first_obs[ok]),
               abs_crossing=np.nanmean(np.abs(mK[ok] - first_obs[ok])),
               median_width=float(np.median(width[ev & ~whole])) if (ev & ~whole).any() else np.nan,
               whole_line_share=float(whole[ev].mean()), empty_share=float(empty[ev].mean()),
               mean_interval_score=float(np.nanmean(isc[ok])), ep_excess_miscov=excess, ep_recovery=rec)
    tg = pd.DataFrame(dict(target=targets.astype(str), eval=ev, yhat=yhat, lo=lo, hi=hi, y_first=yf,
                           y_mature=y, m_first=first_obs, m_mature=mK, interval_score=isc,
                           alpha_issue=alpha_issue if alpha_issue is not None else np.nan))
    return row, tg


def one_series(args):
    series, area = args
    c = CFG[series]
    panels, d1 = build_panel(series, area)
    rows, tgt_rows = [], []
    pdir = ROOT / ARGS.output / "panels"
    for span, (targets, lags, V, yhat) in panels.items():
        pd.DataFrame(V, index=targets.astype(str), columns=[f"v{d}" for d in lags]).assign(
            yhat=yhat).to_csv(pdir / f"{series}_{area}_{span}.csv")
    gq = {span: generic_qmax(V, lags, yhat, c["window"]) for span, (_, lags, V, yhat) in panels.items()}
    jobs = [(span, step, a, var) for span, step, a, var in itertools.product(SPANS, STEPS, ALPHAS, VARIANTS)
            if not (span == "long" and (step != "const_0.02" or a != 0.10))]
    if ARGS.baselines:
        jobs += [(span, "-", a, b) for span, a, b in itertools.product(SPANS, ALPHAS, BASELINES)
                 if not (span == "long" and a != 0.10)]
    for span, step, a, var in jobs:
        targets, lags, V, yhat = panels[span]
        T, W = len(targets), c["window"]
        if var in BASELINES:
            lo, hi = BASELINES[var](V, lags, yhat, a, W)
            row, tg = evaluate(lo, hi, yhat, gq[span], V, targets, a, c)
            row.update(alpha_min=np.nan, alpha_max=np.nan)
        else:
            m, groups = VARIANTS[var]
            r = simulate(m, ReleaseSchedule(lags), T, lambda t, *_: V[t], alpha_star=a,
                         gamma=gamma_fn(step, W), window=W, groups=groups,
                         forecaster=lambda t, j, v: float(yhat[t]))
            row, tg = evaluate(r.lo, r.hi, r.yhat, r.qmax, V, targets, a, c, r.alpha_issue)
            row.update(alpha_min=float(np.min(r.alpha)), alpha_max=float(np.max(r.alpha)))
        row.update(series=series, area=area, d1=d1, span=span, step=step, alpha=a, method=var)
        rows.append(row)
        if span == "primary":
            tgt_rows.append(tg.assign(series=series, area=area, step=step, alpha=a, method=var))
    return rows, pd.concat(tgt_rows)


def main():
    global ARGS
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    ap.add_argument("--workers", type=int, default=7)
    ap.add_argument("--forecaster", choices=["ar_bic", "ar_bic_stationary"], default="ar_bic_stationary",
                    help="ar_bic = protocol Amendment 1; ar_bic_stationary = Deviation 1")
    ap.add_argument("--no-baselines", dest="baselines", action="store_false")
    ARGS = ap.parse_args()
    out = ROOT / ARGS.output
    if out.exists():
        sys.exit(f"refusing to overwrite existing run directory {out}")
    (out / "panels").mkdir(parents=True)
    t0 = time.time()
    jobs = [(s, a) for s in ("gdp", "ip") for a in G7]
    with Pool(ARGS.workers, initializer=_init, initargs=(ARGS,)) as pool:
        res = pool.map(one_series, jobs)
    pd.DataFrame([r for rs, _ in res for r in rs]).to_csv(out / "runs.csv", index=False)
    pd.concat([t for _, t in res]).to_csv(out / "targets.csv.gz", index=False)
    h = hashlib.sha256()
    for f in sorted((ROOT / "src").rglob("*.py")) + [Path(__file__)]:
        h.update(f.read_bytes())
    proto = hashlib.sha256((ROOT / "docs/protocol.md").read_bytes()).hexdigest()
    raw_manifest = json.loads((ROOT / "data/raw/oecd/manifest.json").read_text())
    (out / "manifest.json").write_text(json.dumps({
        "created_unix": time.time(), "elapsed_sec": round(time.time() - t0, 1),
        "forecaster": ARGS.forecaster, "baselines": list(BASELINES) if ARGS.baselines else [],
        "protocol_sha256": proto, "source_sha256": h.hexdigest(),
        "raw_data": {k: v["sha256_uncompressed"] for k, v in raw_manifest["files"].items()},
        "variants": VARIANTS, "steps": STEPS, "alphas": ALPHAS, "spans": SPANS, "cfg": CFG,
        "d1": {f"{k[0]}_{k[1]}": v for k, v in D1.items()},
        "python": sys.version, "numpy": np.__version__, "pandas": pd.__version__,
        "platform": platform.platform()}, indent=2, default=str))
    print(f"done in {time.time() - t0:.1f}s -> {out}")


def _init(a):
    global ARGS
    ARGS = a


if __name__ == "__main__":
    main()
