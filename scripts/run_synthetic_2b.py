"""Phase 2b synthetic checks: step-size schedules, RA-ACI variants, revision-size sweep.

Usage:
    ~/.venvs/raoc/bin/python scripts/run_synthetic_2b.py --seeds 30 --output artifacts/runs/synthetic2b_YYYYMMDD
Refuses to overwrite an existing output directory.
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

from raoc.events import ReleaseSchedule, ar_forecaster, gamma_schedule, simulate  # noqa: E402
from raoc.metrics import summarize  # noqa: E402
from raoc.synthetic import DGPParams, generate, panel_label_fn  # noqa: E402

# name -> (simulate method, groups)
VARIANTS = {
    "aci_first": ("aci_first", None),
    "aci_mature": ("aci_mature", None),
    "ra_aci": ("ra_aci", None),
    "ra_aci_buffer": ("ra_aci_buffer", None),
    "ra_aci_regime": ("ra_aci", "vol"),
    "ra_aci_buffer_regime": ("ra_aci_buffer", "vol"),
    "oracle": ("oracle", None),
}
STEPS = {
    "const_0.005": ("constant", 0.005),
    "const_0.01": ("constant", 0.01),
    "const_0.02": ("constant", 0.02),
    "const_0.05": ("constant", 0.05),
    "decay_0.05": ("decay", 0.05),
    "decay_0.1": ("decay", 0.10),
}
CELLS = [(sc, rv) for sc in ("stable", "stress", "level_shift") for rv in ("news", "noise")]
KD = [(2, 4), (3, 8)]
REV_RATIOS = [0.2, 0.4, 0.6, 0.8]


def _run(panel, sched, T, variant, step, alpha):
    m, groups = VARIANTS[variant]
    kind, g0 = STEPS[step]
    r = simulate(m, sched, T, panel_label_fn(panel), alpha_star=alpha,
                 gamma=gamma_schedule(kind, g0), groups=groups,
                 forecaster=ar_forecaster(0.0, panel.params.phi))
    return summarize(r, regime=panel.regime, shift_time=panel.shift_time)


def job_main(j):
    sc, rv, K, dK, seed, T, alpha = j
    sched = ReleaseSchedule.spread(K, dK)
    panel = generate(T, sched, sc, rv, seed)
    rows = []
    for step in STEPS:
        for v in VARIANTS:
            s = _run(panel, sched, T, v, step, alpha)
            s.update(part="A", scenario=sc, revision=rv, K=K, dK=dK, seed=seed, step=step,
                     method=v, rev_ratio=panel.params.rev_ratio)
            rows.append(s)
    return rows


def job_sweep(j):
    rv, rr, seed, T, alpha = j
    sched = ReleaseSchedule.spread(2, 4)
    panel = generate(T, sched, "stable", rv, seed, DGPParams(rev_ratio=rr))
    rows = []
    for v in ("aci_first", "ra_aci", "aci_mature"):
        s = _run(panel, sched, T, v, "const_0.02", alpha)
        R = panel.vintages[:, -1] - panel.vintages[:, 0]
        s.update(part="C", scenario="stable", revision=rv, K=2, dK=4, seed=seed,
                 step="const_0.02", method=v, rev_ratio=rr, mean_abs_R1=float(np.abs(R).mean()))
        rows.append(s)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", type=int, default=30)
    ap.add_argument("--T", type=int, default=400)
    ap.add_argument("--alpha", type=float, default=0.1)
    ap.add_argument("--output", required=True)
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args()
    out = ROOT / a.output
    if out.exists():
        sys.exit(f"refusing to overwrite existing run directory {out}")
    out.mkdir(parents=True)
    t0 = time.time()
    jm = [(sc, rv, K, dK, s, a.T, a.alpha) for (sc, rv), (K, dK), s in
          itertools.product(CELLS, KD, range(a.seeds))]
    js = [(rv, rr, s, a.T, a.alpha) for rv, rr, s in
          itertools.product(("news", "noise"), REV_RATIOS, range(a.seeds))]
    with Pool(a.workers) as pool:
        rows = [r for rs in pool.map(job_main, jm, chunksize=4) for r in rs]
        rows += [r for rs in pool.map(job_sweep, js, chunksize=8) for r in rs]
    df = pd.DataFrame(rows)
    df.to_csv(out / "runs.csv", index=False)
    h = hashlib.sha256()
    for f in sorted((ROOT / "src").rglob("*.py")) + [Path(__file__)]:
        h.update(f.read_bytes())
    (out / "manifest.json").write_text(json.dumps({
        "created_unix": time.time(), "elapsed_sec": round(time.time() - t0, 1), "args": vars(a),
        "variants": VARIANTS, "steps": STEPS, "cells": CELLS, "K_dK": KD, "rev_ratios": REV_RATIOS,
        "decay_form": "gamma0 * (1 + t/50) ** -0.5", "source_sha256": h.hexdigest(),
        "python": sys.version, "numpy": np.__version__, "pandas": pd.__version__,
        "platform": platform.platform()}, indent=2, default=str))
    print(f"wrote {len(df)} rows to {out} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
