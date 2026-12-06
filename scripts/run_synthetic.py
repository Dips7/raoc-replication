"""Phase 2 synthetic study.

Usage:
    ~/.venvs/raoc/bin/python scripts/run_synthetic.py --seeds 30 --output artifacts/runs/synthetic_YYYYMMDD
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

from raoc.events import METHODS, ReleaseSchedule, ar_forecaster, simulate  # noqa: E402
from raoc.metrics import summarize  # noqa: E402
from raoc.synthetic import adversarial_label_fn, generate, panel_label_fn  # noqa: E402

KD = [(2, 2), (2, 4), (2, 8), (3, 4), (3, 8), (5, 8)]
CELLS = [("stable", "news"), ("stable", "noise"), ("stress", "news"), ("stress", "noise"),
         ("level_shift", "news"), ("level_shift", "noise"), ("adversarial", "-")]
GAMMAS = [0.01, 0.05]


def one(job):
    scenario, revision, K, dK, gamma, seed, T, alpha_star = job
    sched = ReleaseSchedule.spread(K, dK)
    rows = []
    if scenario == "adversarial":
        panel = None
    else:
        panel = generate(T, sched, scenario, revision, seed)
    for m in METHODS:
        if panel is None:
            r = simulate(m, sched, T, adversarial_label_fn(K), alpha_star=alpha_star, gamma=gamma)
            s = summarize(r)
        else:
            r = simulate(m, sched, T, panel_label_fn(panel), alpha_star=alpha_star, gamma=gamma,
                         forecaster=ar_forecaster(0.0, panel.params.phi))
            s = summarize(r, regime=panel.regime, shift_time=panel.shift_time)
        s.update(scenario=scenario, revision=revision, K=K, dK=dK, lags=str(sched.lags),
                 gamma=gamma, seed=seed, method=m)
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

    jobs = []
    for (sc, rv), (K, dK), g in itertools.product(CELLS, KD, GAMMAS):
        seeds = [0] if sc == "adversarial" else range(a.seeds)  # adversary is deterministic
        jobs += [(sc, rv, K, dK, g, s, a.T, a.alpha) for s in seeds]
    t0 = time.time()
    with Pool(a.workers) as pool:
        rows = [r for rs in pool.map(one, jobs, chunksize=8) for r in rs]
    df = pd.DataFrame(rows)
    df.to_csv(out / "runs.csv", index=False)

    src_hash = hashlib.sha256()
    for f in sorted((ROOT / "src").rglob("*.py")) + [Path(__file__)]:
        src_hash.update(f.read_bytes())
    manifest = {
        "created_unix": time.time(), "elapsed_sec": round(time.time() - t0, 1),
        "args": vars(a), "n_jobs": len(jobs), "n_rows": len(df),
        "cells": CELLS, "K_dK": KD, "gammas": GAMMAS, "methods": METHODS,
        "source_sha256": src_hash.hexdigest(),
        "python": sys.version, "numpy": np.__version__, "pandas": pd.__version__,
        "platform": platform.platform(),
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2, default=str))
    print(f"wrote {len(df)} rows to {out} in {manifest['elapsed_sec']}s")


if __name__ == "__main__":
    main()
