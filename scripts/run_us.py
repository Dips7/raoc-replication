"""US Tier 1 from OECD vintages (protocol.md, Deviation 3).

Usage:
    ~/.venvs/raoc/bin/python scripts/run_us.py --output artifacts/runs/us_YYYYMMDD
Same outputs as run_oecd.py (runs.csv, targets.csv.gz, panels/, manifest.json), with area = "USA".
Rows carry a second episode (ep2_*) for CPI: the 2021 inflation surge.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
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

_spec = importlib.util.spec_from_file_location("run_oecd", ROOT / "scripts" / "run_oecd.py")
RO = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(RO)
evaluate, generic_qmax, gamma_fn = RO.evaluate, RO.generic_qmax, RO.gamma_fn
VARIANTS, STEPS, ALPHAS, SPANS = RO.VARIANTS, RO.STEPS, RO.ALPHAS, RO.SPANS

M = dict(freq="M", K=13, K_sens=25, window=120, ep="2020-01", ep_len=24)
CFG = {"gdp": dict(freq="Q", K=5, K_sens=9, window=40, activity=None, transform="dlog", ep="2020Q1", ep_len=8),
       "emp": dict(M, activity="_T", transform="dlog"),
       "ip": dict(M, activity="BTE", transform="dlog"),
       "retail": dict(M, activity="G47", transform="dlog"),
       "unemp": dict(M, activity="_T", transform="diff"),
       "cpi": dict(M, activity="_Z", transform="dlog", ep2="2021-04", ep2_len=24)}
FORECASTER = "ar_bic_stationary"


def build_panel(series):
    c = CFG[series]
    ed = load_oecd(ROOT / "data/raw/oecd" / f"{series}_USA.csv.gz", c["activity"], c["transform"])
    first_ed = ed.editions[0].asfreq(c["freq"], how="end")
    last_ed = ed.editions[-1].asfreq(c["freq"], how="end")
    probe = pd.period_range(first_ed, last_ed - 14, freq=c["freq"])
    d1 = int(choose_d1(first_release_lags(ed, probe)))
    assert 0 <= d1 <= 6, (series, d1)
    out = {}
    for span in SPANS:
        K = c["K"] if span == "primary" else c["K_sens"]
        lags = tuple(d1 + k for k in range(K))
        targets = pd.period_range(first_ed - d1, last_ed - lags[-1], freq=c["freq"])
        out[span] = (targets, lags, vintage_matrix(ed, targets, lags))
    idx = out["long"][0].union(out["primary"][0])
    fc = pd.Series(realtime_ar_forecasts(ed, idx, c["window"], stationary=True), index=idx)
    return {span: (t, lags, V, fc.reindex(t).values) for span, (t, lags, V) in out.items()}, d1


def one_series(args):
    series, outdir = args
    c = CFG[series]
    panels, d1 = build_panel(series)
    for span, (targets, lags, V, yhat) in panels.items():
        pd.DataFrame(V, index=targets.astype(str), columns=[f"v{d}" for d in lags]).assign(
            yhat=yhat).to_csv(Path(outdir) / "panels" / f"{series}_USA_{span}.csv")
    gq = {span: generic_qmax(V, lags, yhat, c["window"]) for span, (_, lags, V, yhat) in panels.items()}
    jobs = [(span, step, a, var) for span, step, a, var in itertools.product(SPANS, STEPS, ALPHAS, VARIANTS)
            if not (span == "long" and (step != "const_0.02" or a != 0.10))]
    jobs += [(span, "-", a, b) for span, a, b in itertools.product(SPANS, ALPHAS, BASELINES)
             if not (span == "long" and a != 0.10)]
    rows, tgt_rows = [], []
    for span, step, a, var in jobs:
        targets, lags, V, yhat = panels[span]
        T, W = len(targets), c["window"]
        if var in BASELINES:
            lo, hi = BASELINES[var](V, lags, yhat, a, W)
            qm, ai, amin, amax = gq[span], None, np.nan, np.nan
        else:
            m, groups = VARIANTS[var]
            r = simulate(m, ReleaseSchedule(lags), T, lambda t, *_: V[t], alpha_star=a,
                         gamma=gamma_fn(step, W), window=W, groups=groups,
                         forecaster=lambda t, j, v: float(yhat[t]))
            lo, hi, yhat_m, qm, ai = r.lo, r.hi, r.yhat, r.qmax, r.alpha_issue
            amin, amax = float(np.min(r.alpha)), float(np.max(r.alpha))
        yh = yhat if var in BASELINES else yhat_m
        row, tg = evaluate(lo, hi, yh, qm, V, targets, a, c, ai)
        if "ep2" in c:
            r2, _ = evaluate(lo, hi, yh, qm, V, targets, a, dict(c, ep=c["ep2"], ep_len=c["ep2_len"]), ai)
            row.update(ep2=c["ep2"], ep2_excess_miscov=r2["ep_excess_miscov"], ep2_recovery=r2["ep_recovery"])
        row.update(alpha_min=amin, alpha_max=amax, series=series, area="USA", d1=d1, span=span,
                   step=step, alpha=a, method=var)
        rows.append(row)
        if span == "primary":
            tgt_rows.append(tg.assign(series=series, area="USA", step=step, alpha=a, method=var))
    return rows, pd.concat(tgt_rows), (series, d1)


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
        res = pool.map(one_series, [(s, str(out)) for s in CFG])
    pd.DataFrame([r for rs, _, _ in res for r in rs]).to_csv(out / "runs.csv", index=False)
    pd.concat([t for _, t, _ in res]).to_csv(out / "targets.csv.gz", index=False)
    h = hashlib.sha256()
    for f in sorted((ROOT / "src").rglob("*.py")) + [Path(__file__), ROOT / "scripts/run_oecd.py"]:
        h.update(f.read_bytes())
    raw = json.loads((ROOT / "data/raw/oecd/manifest.json").read_text())["files"]
    (out / "manifest.json").write_text(json.dumps({
        "created_unix": time.time(), "elapsed_sec": round(time.time() - t0, 1), "suite": "us_oecd_vintages",
        "forecaster": FORECASTER, "baselines": list(BASELINES), "d1": {s: d for _, _, (s, d) in res},
        "protocol_sha256": hashlib.sha256((ROOT / "docs/protocol.md").read_bytes()).hexdigest(),
        "source_sha256": h.hexdigest(),
        "raw_data": {f"{s}_USA.csv.gz": raw[f"{s}_USA.csv.gz"]["sha256_uncompressed"] for s in CFG},
        "cfg": CFG, "variants": VARIANTS, "steps": STEPS, "alphas": ALPHAS, "spans": SPANS,
        "python": sys.version, "numpy": np.__version__, "pandas": pd.__version__,
        "platform": platform.platform()}, indent=2, default=str))
    print(f"done in {time.time() - t0:.1f}s -> {out}; d1 = {dict(r[2] for r in res)}")


if __name__ == "__main__":
    main()
