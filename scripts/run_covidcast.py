"""Protocol v3 Study A: doctor-visits/smoothed_adj_cli, 51 states, daily. One pass; refuses to overwrite.

Usage: ~/.venvs/raoc/bin/python -I scripts/run_covidcast.py --output artifacts/runs/covidcast_v3_YYYYMMDD
Writes targets/<state>.csv.gz (one row per span/method/setting/alpha/day), panels/, timing.csv, manifest.json.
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
from raoc.baselines import BASELINES, saocp  # noqa: E402
from raoc.events import ReleaseSchedule, simulate  # noqa: E402
from raoc.realdata import covidcast_panel, day_index  # noqa: E402
from raoc.rqt import simulate_qt  # noqa: E402

_s = importlib.util.spec_from_file_location("ro", ROOT / "scripts/run_oecd.py")
RO = importlib.util.module_from_spec(_s)
_s.loader.exec_module(RO)

STATES = ["ak", "al", "ar", "az", "ca", "co", "ct", "dc", "de", "fl", "ga", "hi", "ia", "id", "il", "in", "ks",
          "ky", "la", "ma", "md", "me", "mi", "mn", "mo", "ms", "mt", "nc", "nd", "ne", "nh", "nj", "nm", "nv",
          "ny", "oh", "ok", "or", "pa", "ri", "sc", "sd", "tn", "tx", "ut", "va", "vt", "wa", "wi", "wv", "wy"]
FIRST, LAST = 20200504, 20260727                       # Amendment 0, item 3
SPANS = {"primary": (4, 5, 7, 10, 14, 21, 28, 42, 56),  # mature 56
         "mature42": (4, 5, 7, 10, 14, 21, 28, 42)}      # sensitivity (Amendment 0, item 2)
W = 180
MAX_LAG = 56
ACI = ["aci_first", "aci_mature", "ra_aci", "oracle"]
QT = ["qt_first", "qt_mature", "ra_qt", "qt_oracle"]
DATA = ROOT / "data/raw/covidcast"


def jobs_for(span):
    J = []
    full = span == "primary"
    settings_aci = [(0.02, 0.1), (0.02, 0.2), (0.01, 0.1), (0.05, 0.1)] if full else [(0.02, 0.1)]
    settings_qt = ([("asym", 0.1, 0.1), ("asym", 0.1, 0.2), ("asym", 0.05, 0.1), ("asym", 0.2, 0.1),
                    ("sym", 0.1, 0.1), ("sym", 0.1, 0.2)] if full else [("asym", 0.1, 0.1), ("sym", 0.1, 0.1)])
    for g, a in settings_aci:
        J += [("aci", m, dict(gamma=g), a) for m in ACI]
    for sd, lr, a in settings_qt:
        J += [("qt", m, dict(sides=sd, lr=lr), a) for m in QT]
    for a in ([0.1, 0.2] if full else [0.1]):
        J += [("base", b, {}, a) for b in BASELINES]
    return J


def evaluate(lo, hi, yhat, qmax, V, days, a):
    T = len(days)
    y = V[:, -1]
    k1 = np.argmax(np.isfinite(V), 1)
    yf = np.where(np.isfinite(V).any(1), V[np.arange(T), k1], np.nan)
    with np.errstate(invalid="ignore"):
        mK = np.where(np.isfinite(y), (~((lo <= y) & (y <= hi))).astype(float), np.nan)
        m1 = np.where(np.isfinite(yf), (~((lo <= yf) & (yf <= hi))).astype(float), np.nan)
        whole = np.isinf(lo) & np.isinf(hi) & (lo < hi)
        empty = lo > hi
        los, his = np.where(whole, yhat - qmax, lo), np.where(whole, yhat + qmax, hi)
        isc = (np.where(empty, 0.0, his - los) + np.where(~empty & (y < los), (2 / a) * (los - y), 0)
               + np.where(~empty & (y > his), (2 / a) * (y - his), 0) + np.where(empty, (2 / a) * np.abs(y - yhat), 0))
        isc = np.where(np.isfinite(y), isc, np.nan)
    return pd.DataFrame(dict(day=days, t=np.arange(T), eval=np.arange(T) >= W, yhat=yhat, lo=lo, hi=hi,
                             y_first=yf, y_mature=y, m_first=m1, m_mature=mK, interval_score=isc,
                             whole=whole, empty=empty))


def one_state(args):
    st, outdir, datadir = args
    rows = json.loads(gzip.decompress((Path(datadir) / f"doctor-visits_{st}.json.gz").read_bytes()))
    V0, yhat, days, tab = covidcast_panel(rows, SPANS["primary"], FIRST, LAST, window=W, pmax=7,
                                          offset=0.01, max_lag=MAX_LAG)      # yhat shared by both spans
    idx = np.array([day_index(d) for d in days])
    tgs, timing = [], []
    for span, lags in SPANS.items():
        V = tab.asof(idx[:, None], np.asarray(lags)[None, :])
        pd.DataFrame(V, columns=[f"lag{L}" for L in lags]).assign(day=days, yhat=yhat).to_csv(
            Path(outdir) / "panels" / f"{st}_{span}.csv.gz", index=False)
        T, sch = len(days), ReleaseSchedule(lags)
        gq = RO.generic_qmax(V, lags, yhat, W)
        lab = lambda t, *_: V[t]  # noqa: E731
        fc = lambda t, j, v: float(yhat[t])  # noqa: E731
        for fam, m, kw, a in jobs_for(span):
            t0 = time.time()
            if fam == "aci":
                r = simulate(m, sch, T, lab, alpha_star=a, gamma=kw["gamma"], window=W, forecaster=fc)
                tg = evaluate(r.lo, r.hi, yhat, r.qmax, V, days, a)
                tag = f"g{kw['gamma']}"
            elif fam == "qt":
                r = simulate_qt(m, sch, T, lab, alpha_star=a, lr=kw["lr"], burn=W, sides=kw["sides"], forecaster=fc)
                tg = evaluate(r.lo, r.hi, yhat, gq, V, days, a)
                tag = f"lr{kw['lr']}"
                m = f"{m}_{kw['sides']}"
            else:
                if m == "saocp":
                    lo, hi = saocp(V, lags, yhat, a, W, n_cal=max(10, W - lags[-1]))
                else:
                    lo, hi = BASELINES[m](V, lags, yhat, a, W)
                tg = evaluate(lo, hi, yhat, gq, V, days, a)
                tag = "-"
            timing.append(dict(state=st, span=span, method=m, setting=tag, alpha=a, sec=time.time() - t0))
            tgs.append(tg.assign(state=st, span=span, method=m, setting=tag, alpha=a))
    out = pd.concat(tgs)
    out.to_csv(Path(outdir) / "targets" / f"{st}.csv.gz", index=False, float_format="%.6g")
    return pd.DataFrame(timing)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--data-dir", default=str(DATA))
    ap.add_argument("--states", default=",".join(STATES))
    args = ap.parse_args()
    out = ROOT / args.output
    if out.exists():
        sys.exit(f"refusing to overwrite existing run directory {out}")
    (out / "panels").mkdir(parents=True)
    (out / "targets").mkdir()
    states = args.states.split(",")
    t0 = time.time()
    with Pool(args.workers) as pool:
        timing = pool.map(one_state, [(s, str(out), args.data_dir) for s in states])
    pd.concat(timing).to_csv(out / "timing.csv", index=False)
    h = hashlib.sha256()
    for f in sorted((ROOT / "src").rglob("*.py")) + [Path(__file__)]:
        h.update(f.read_bytes())
    mf = Path(args.data_dir) / "manifest.json"
    raw = json.loads(mf.read_text())["files"] if mf.exists() else {}
    (out / "manifest.json").write_text(json.dumps({
        "created_unix": time.time(), "elapsed_sec": round(time.time() - t0, 1),
        "protocol_v3_sha256": hashlib.sha256((ROOT / "docs/protocol_v3.md").read_bytes()).hexdigest(),
        "source_sha256": h.hexdigest(), "data_dir": str(args.data_dir),
        "raw_data": {k: v["sha256_uncompressed"] for k, v in raw.items()},
        "states": states, "first": FIRST, "last": LAST, "spans": {k: list(v) for k, v in SPANS.items()},
        "window": W, "python": sys.version, "numpy": np.__version__, "pandas": pd.__version__,
        "platform": platform.platform()}, indent=2))
    print(f"done in {time.time() - t0:.1f}s -> {out}")


if __name__ == "__main__":
    main()
