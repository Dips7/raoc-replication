"""Tier 2: IMF WEO pooled-panel evaluation (protocol Amendment 2).

Usage: ~/.venvs/raoc/bin/python scripts/run_weo.py --output artifacts/runs/weo_YYYYMMDD
Writes runs.csv (pooled metrics), countries.csv (per-country metrics), targets.csv.gz, manifest.json.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import platform
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from raoc.baselines import BASELINES, agaci, kuang, pid, saocp  # noqa: E402
from raoc.events import ReleaseSchedule, simulate  # noqa: E402
from raoc.realdata import WEO_COUNTRIES, load_weo, weo_panel  # noqa: E402

BLOCK, N_C = 30, len(WEO_COUNTRIES)
W_YEARS, EVAL_START = 5, 2014
SUBJECTS = {"gdp": "NGDP_RPCH", "cpi": "PCPIPCH"}
SPANS = {"primary": ((1, 2), list(range(2009, 2023))), "long": ((1, 2, 3), list(range(2009, 2022)))}
VARIANTS = ["aci_first", "aci_mature", "ra_aci", "oracle"]
STEPS = ["const_0.02", "const_0.01", "const_0.05", "decay_0.05"]
ALPHAS = [0.10, 0.20]
EPISODE = (2020, 2021)


def gamma_fn(step, yr, years):
    kind, g0 = step.split("_")
    g0 = float(g0)
    if kind == "const":
        return g0
    # decay counted in real targets from the first evaluated target (protocol §1)
    def g(slot):
        if slot >= len(yr) or yr[slot] < 0:
            return g0
        n = (years.index(int(yr[slot])) - (EVAL_START - years[0])) * N_C + (slot % BLOCK)
        return g0 * (1.0 + max(0, n) / 50.0) ** -0.5
    return g


def baseline(name, V, lags, yhat, a):
    W = W_YEARS * N_C                        # window counted in real targets
    if name.startswith("kuang_"):
        return kuang(name.split("_")[1], V, lags, yhat, a)
    if name == "agaci":
        return agaci(V, lags, yhat, a, W)
    if name == "saocp":                       # mature scores available at the first evaluated issue
        return saocp(V, lags, yhat, a, W, n_cal=(EVAL_START - 2009 - len(lags) - 1 + 1) * N_C)
    if name == "pid":
        return pid(V, lags, yhat, a, W)
    raise KeyError(name)


def evaluate(lo, hi, yhat, qmax, V, yr, ct, a):
    real = yr >= 0
    y = V[:, -1]
    k_first = np.where(np.isfinite(V).any(1), np.argmax(np.isfinite(V), 1), 0)
    yf = np.where(np.isfinite(V).any(1), V[np.arange(len(V)), k_first], np.nan)
    with np.errstate(invalid="ignore"):
        mK = np.where(np.isfinite(y), (~((lo <= y) & (y <= hi))).astype(float), np.nan)
        m1 = np.where(np.isfinite(yf), (~((lo <= yf) & (yf <= hi))).astype(float), np.nan)
        whole = np.isinf(lo) & np.isinf(hi) & (lo < hi)
        empty = lo > hi
        los, his = np.where(whole, yhat - qmax, lo), np.where(whole, yhat + qmax, hi)
        isc = (np.where(empty, 0.0, his - los) + np.where(~empty & (y < los), (2 / a) * (los - y), 0)
               + np.where(~empty & (y > his), (2 / a) * (y - his), 0) + np.where(empty, (2 / a) * np.abs(y - yhat), 0))
    ev = real & (yr >= EVAL_START) & np.isfinite(yhat)
    ok = ev & np.isfinite(mK)
    epi = ok & (yr >= EPISODE[0]) & (yr <= EPISODE[1])
    tg = pd.DataFrame(dict(year=yr, country=ct, eval=ev, yhat=yhat, lo=lo, hi=hi, y_first=yf, y_mature=y,
                           m_first=m1, m_mature=mK, interval_score=isc, whole=whole))[real]
    row = dict(n_eval=int(ok.sum()), final_coverage=1 - np.nanmean(mK[ok]), first_coverage=1 - np.nanmean(m1[ok]),
               net_crossing=np.nanmean(mK[ok] - m1[ok]),
               median_width=float(np.median((hi - lo)[ev & ~whole & ~empty])) if (ev & ~whole & ~empty).any() else np.nan,
               whole_line_share=float(whole[ev].mean()), empty_share=float(empty[ev].mean()),
               mean_interval_score=float(np.nanmean(isc[ok])), ep_excess_miscov=float(np.nanmean(mK[epi]) - a))
    return row, tg


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    args = ap.parse_args()
    out = ROOT / args.output
    if out.exists():
        sys.exit(f"refusing to overwrite existing run directory {out}")
    out.mkdir(parents=True)
    t0 = time.time()
    weo = load_weo(ROOT / "data/raw/weo")
    rows, crow, tgs = [], [], []
    for (var, subj), (span, (ds, years)) in itertools.product(SUBJECTS.items(), SPANS.items()):
        V, yhat, yr, ct, lags = weo_panel(weo, subj, ds, years, block=BLOCK)
        T = len(yr)
        sch = ReleaseSchedule(lags)
        from importlib.util import module_from_spec, spec_from_file_location
        spec = spec_from_file_location("ro", ROOT / "scripts/run_oecd.py")
        ro = module_from_spec(spec)
        spec.loader.exec_module(ro)
        gq = ro.generic_qmax(V, lags, yhat, W_YEARS * BLOCK)
        jobs = [(st, a, m) for st, a, m in itertools.product(STEPS, ALPHAS, VARIANTS)
                if span == "primary" or (st == "const_0.02" and a == 0.10)]
        jobs += [("-", a, b) for a, b in itertools.product(ALPHAS, BASELINES) if span == "primary" or a == 0.10]
        for st, a, m in jobs:
            if m in BASELINES:
                lo, hi = baseline(m, V, lags, yhat, a)
                row, tg = evaluate(lo, hi, yhat, gq, V, yr, ct, a)
                ai = np.full(T, np.nan)
            else:
                r = simulate(m, sch, T, lambda t, *_: V[t], alpha_star=a, gamma=gamma_fn(st, yr, years),
                             window=W_YEARS * BLOCK, forecaster=lambda t, j, v: float(yhat[t]))
                row, tg = evaluate(r.lo, r.hi, yhat, r.qmax, V, yr, ct, a)
                ai = r.alpha_issue
            meta = dict(variable=var, span=span, step=st, alpha=a, method=m, K=len(ds), lags=str(lags))
            rows.append(dict(row, **meta))
            tg = tg.assign(alpha_issue=ai[yr >= 0], **meta)
            for c, g in tg[tg["eval"]].groupby("country"):
                ep = g[(g.year >= EPISODE[0]) & (g.year <= EPISODE[1])]
                crow.append(dict(meta, country=c, n=int(g.m_mature.notna().sum()),
                                 final_coverage=1 - g.m_mature.mean(), mean_interval_score=g.interval_score.mean(),
                                 ep_excess_miscov=ep.m_mature.mean() - a, whole_line_share=g.whole.mean()))
            if span == "primary":
                tgs.append(tg)
    pd.DataFrame(rows).to_csv(out / "runs.csv", index=False)
    pd.DataFrame(crow).to_csv(out / "countries.csv", index=False)
    pd.concat(tgs).to_csv(out / "targets.csv.gz", index=False)
    h = hashlib.sha256()
    for f in sorted((ROOT / "src").rglob("*.py")) + [Path(__file__)]:
        h.update(f.read_bytes())
    raw = json.loads((ROOT / "data/raw/weo/manifest.json").read_text())
    (out / "manifest.json").write_text(json.dumps({
        "created_unix": time.time(), "elapsed_sec": round(time.time() - t0, 1),
        "protocol_sha256": hashlib.sha256((ROOT / "docs/protocol.md").read_bytes()).hexdigest(),
        "source_sha256": h.hexdigest(), "raw_data": {k: v["sha256_uncompressed"] for k, v in raw["files"].items()},
        "countries": WEO_COUNTRIES, "block": BLOCK, "window_years": W_YEARS, "eval_start": EVAL_START,
        "spans": {k: [list(v[0]), v[1]] for k, v in SPANS.items()}, "steps": STEPS, "alphas": ALPHAS,
        "baselines": list(BASELINES), "python": sys.version, "numpy": np.__version__, "pandas": pd.__version__,
        "platform": platform.platform()}, indent=2))
    print(f"done in {time.time() - t0:.1f}s -> {out}")


if __name__ == "__main__":
    main()
