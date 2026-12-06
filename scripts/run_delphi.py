"""Protocol v2: Delphi FluView evaluation. One pass; refuses to overwrite.
Usage: ~/.venvs/raoc/bin/python scripts/run_delphi.py --output artifacts/runs/delphi_v2_YYYYMMDD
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
from raoc.realdata import delphi_panel  # noqa: E402
from raoc.rqt import simulate_qt  # noqa: E402

_s = importlib.util.spec_from_file_location("ro", ROOT / "scripts/run_oecd.py")
RO = importlib.util.module_from_spec(_s)
_s.loader.exec_module(RO)

REGIONS = ["nat"] + [f"hhs{i}" for i in range(1, 11)]
SPANS = {"primary": ((0, 1, 2, 3, 4, 6, 8, 12), 201001, 202540),
         "long": ((0, 1, 2, 3, 4, 6, 8, 12, 26), 201001, 202526)}
W = 156
ACI = ["aci_first", "aci_mature", "ra_aci", "oracle"]
QT = ["qt_first", "qt_mature", "ra_qt", "qt_oracle"]


def jobs_for(span):
    J = []
    settings_aci = [(0.02, 0.1)] if span == "long" else [(0.02, 0.1), (0.02, 0.2), (0.01, 0.1), (0.05, 0.1)]
    settings_qt = ([("asym", 0.1, 0.1), ("sym", 0.1, 0.1)] if span == "long" else
                   [("asym", 0.1, 0.1), ("asym", 0.1, 0.2), ("asym", 0.05, 0.1), ("asym", 0.2, 0.1),
                    ("sym", 0.1, 0.1), ("sym", 0.1, 0.2)])
    for g, a in settings_aci:
        J += [("aci", m, dict(gamma=g), a) for m in ACI]
    for sd, lr, a in settings_qt:
        J += [("qt", m, dict(sides=sd, lr=lr), a) for m in QT]
    for a in ([0.1] if span == "long" else [0.1, 0.2]):
        J += [("base", b, {}, a) for b in BASELINES]
    return J


def evaluate(lo, hi, yhat, qmax, V, eps, a):
    T = len(eps)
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
    return pd.DataFrame(dict(epiweek=eps, t=np.arange(T), eval=np.arange(T) >= W, yhat=yhat, lo=lo, hi=hi,
                             y_first=yf, y_mature=y, m_first=m1, m_mature=mK, interval_score=isc,
                             whole=whole, empty=empty))


def one_region(args):
    reg, outdir = args
    rows = json.loads(gzip.decompress((ROOT / f"data/raw/delphi/fluview_{reg}.json.gz").read_bytes()))
    tgs = []
    for span, (lags, e0, e1) in SPANS.items():
        V, yhat, eps, _ = delphi_panel(rows, lags, e0, e1, window=W)
        pd.DataFrame(V, columns=[f"lag{L}" for L in lags]).assign(epiweek=eps, yhat=yhat).to_csv(
            Path(outdir) / "panels" / f"{reg}_{span}.csv", index=False)
        T, sch = len(eps), ReleaseSchedule(lags)
        gq = RO.generic_qmax(V, lags, yhat, W)
        lab = lambda t, *_: V[t]
        fc = lambda t, j, v: float(yhat[t])
        for fam, m, kw, a in jobs_for(span):
            if fam == "aci":
                r = simulate(m, sch, T, lab, alpha_star=a, gamma=kw["gamma"], window=W, forecaster=fc)
                tg = evaluate(r.lo, r.hi, yhat, r.qmax, V, eps, a)
                tag = f"g{kw['gamma']}"
            elif fam == "qt":
                r = simulate_qt(m, sch, T, lab, alpha_star=a, lr=kw["lr"], burn=W, sides=kw["sides"], forecaster=fc)
                tg = evaluate(r.lo, r.hi, yhat, gq, V, eps, a)
                tag = f"lr{kw['lr']}"
                m = f"{m}_{kw['sides']}"
            else:
                if m == "saocp":
                    lo, hi = saocp(V, lags, yhat, a, W, n_cal=max(10, W - lags[-1]))
                else:
                    lo, hi = BASELINES[m](V, lags, yhat, a, W)
                tg = evaluate(lo, hi, yhat, gq, V, eps, a)
                tag = "-"
            tgs.append(tg.assign(region=reg, span=span, method=m, setting=tag, alpha=a))
    return pd.concat(tgs)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    ap.add_argument("--workers", type=int, default=6)
    args = ap.parse_args()
    out = ROOT / args.output
    if out.exists():
        sys.exit(f"refusing to overwrite existing run directory {out}")
    (out / "panels").mkdir(parents=True)
    t0 = time.time()
    with Pool(args.workers) as pool:
        res = pool.map(one_region, [(r, str(out)) for r in REGIONS])
    pd.concat(res).to_csv(out / "targets.csv.gz", index=False)
    h = hashlib.sha256()
    for f in sorted((ROOT / "src").rglob("*.py")) + [Path(__file__)]:
        h.update(f.read_bytes())
    raw = json.loads((ROOT / "data/raw/delphi/manifest.json").read_text())
    (out / "manifest.json").write_text(json.dumps({
        "created_unix": time.time(), "elapsed_sec": round(time.time() - t0, 1),
        "protocol_v2_sha256": hashlib.sha256((ROOT / "docs/protocol_v2.md").read_bytes()).hexdigest(),
        "source_sha256": h.hexdigest(), "raw_data": {k: v["sha256_uncompressed"] for k, v in raw["files"].items()},
        "regions": REGIONS, "spans": {k: [list(v[0]), v[1], v[2]] for k, v in SPANS.items()}, "window": W,
        "python": sys.version, "numpy": np.__version__, "pandas": pd.__version__,
        "platform": platform.platform()}, indent=2))
    print(f"done in {time.time() - t0:.1f}s -> {out}")


if __name__ == "__main__":
    main()
