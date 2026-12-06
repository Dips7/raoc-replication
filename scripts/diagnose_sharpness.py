"""Diagnostic (not pre-registered): why do Kuang's batch methods beat RA-ACI on interval score?

Re-runs ACI-type methods on the saved vintage panels of a run directory with two changes, alone
and together:
  * expanding calibration window (all past scores, like Kuang) instead of 40 / 120;
  * cap_whole: a whole-line interval becomes yhat +/- max calibration score.
Compares to Kuang OT and Kuang RA recomputed on the same panels.

Usage: ~/.venvs/raoc/bin/python scripts/diagnose_sharpness.py artifacts/runs/<run> [...]
Writes <run>/diagnostics/sharpness.csv and sharpness.md.
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from raoc.baselines import BASELINES  # noqa: E402
from raoc.events import ReleaseSchedule, simulate  # noqa: E402

_spec = importlib.util.spec_from_file_location("run_oecd", ROOT / "scripts" / "run_oecd.py")
RO = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(RO)

CFG = {"gdp": dict(freq="Q", window=40, ep="2020Q1", ep_len=8)}
for s in ("ip", "emp", "retail", "unemp", "cpi"):
    CFG[s] = dict(freq="M", window=120, ep="2020-01", ep_len=24)

VARS = {  # name: (method, expanding, cap_whole)
    "ra_aci": ("ra_aci", False, False), "ra_aci_exp": ("ra_aci", True, False),
    "ra_aci_cap": ("ra_aci", False, True), "ra_aci_exp_cap": ("ra_aci", True, True),
    "aci_mature": ("aci_mature", False, False), "aci_mature_exp_cap": ("aci_mature", True, True),
}


def main(run_dirs):
    for rd in run_dirs:
        run = ROOT / rd
        rows = []
        for f in sorted((run / "panels").glob("*_primary.csv")):
            series, area = f.stem.split("_")[:2]
            c = CFG[series]
            P = pd.read_csv(f, index_col=0)
            targets = pd.PeriodIndex(P.index, freq=c["freq"])
            lags = tuple(int(x[1:]) for x in P.columns if x.startswith("v"))
            V = P[[x for x in P.columns if x.startswith("v")]].values
            yhat = P.yhat.values
            T, W = len(targets), c["window"]
            gq = RO.generic_qmax(V, lags, yhat, W)
            for name, (m, exp, cap) in VARS.items():
                r = simulate(m, ReleaseSchedule(lags), T, lambda t, *_: V[t], alpha_star=0.1, gamma=0.02,
                             window=10 ** 6 if exp else W, cap_whole=cap,
                             forecaster=lambda t, j, v: float(yhat[t]))
                row, tg = RO.evaluate(r.lo, r.hi, r.yhat, gq, V, targets, 0.1, c, r.alpha_issue)
                rows.append(dict(row, series=series, area=area, method=name, _is=tg.interval_score.values,
                                 _ev=tg["eval"].values))
            for b in ("kuang_ot", "kuang_ra"):
                lo, hi = BASELINES[b](V, lags, yhat, 0.1, W)
                row, tg = RO.evaluate(lo, hi, yhat, gq, V, targets, 0.1, c)
                rows.append(dict(row, series=series, area=area, method=b, _is=tg.interval_score.values,
                                 _ev=tg["eval"].values))
        D = pd.DataFrame(rows)
        # paired DM vs Kuang OT per unit
        out = []
        for (s, a), g in D.groupby(["series", "area"]):
            ot = g[g.method == "kuang_ot"].iloc[0]
            for _, x in g.iterrows():
                ok = x._ev & np.isfinite(x._is) & np.isfinite(ot._is)
                z = RO_dm(x._is[ok] - ot._is[ok]) if x.method != "kuang_ot" else np.nan
                out.append(dict(unit=f"{s}_{a}", method=x.method, final_cov=x.final_coverage,
                                IS=x.mean_interval_score, IS_ratio_to_OT=x.mean_interval_score / ot.mean_interval_score,
                                dm_z_vs_OT=z, whole=x.whole_line_share, ep_excess=x.ep_excess_miscov,
                                recovery=x.ep_recovery))
        O = pd.DataFrame(out)
        (run / "diagnostics").mkdir(exist_ok=True)
        O.to_csv(run / "diagnostics" / "sharpness.csv", index=False)
        summ = O.groupby("method").agg(final_cov=("final_cov", "mean"), worst_cov=("final_cov", "min"),
                                       IS_ratio_to_OT=("IS_ratio_to_OT", "median"),
                                       beats_OT=("IS_ratio_to_OT", lambda v: f"{int((v < 1).sum())}/{len(v)}"),
                                       sig_worse_than_OT=("dm_z_vs_OT", lambda v: int((v > 1.96).sum())),
                                       sig_better_than_OT=("dm_z_vs_OT", lambda v: int((v < -1.96).sum())),
                                       whole=("whole", "mean"), ep_excess=("ep_excess", "mean"),
                                       recovery=("recovery", "mean"))
        summ = summ.loc[[m for m in list(VARS) + ["kuang_ra", "kuang_ot"]]]
        md = [f"# Sharpness diagnostic ({run.name}) — not pre-registered\n",
              "γ = 0.02, α* = 0.10, primary span. `exp` = expanding calibration window; `cap` = whole-line "
              "intervals replaced by ŷ ± max calibration score. IS ratio: median over series of mean IS / Kuang OT's. "
              "DM: unadjusted two-sided 5%.\n", summ.round(3).to_markdown(), "\n## Per series\n",
              O.pivot(index="unit", columns="method", values="IS_ratio_to_OT")[list(summ.index)].round(3).to_markdown(),
              "\n", O.pivot(index="unit", columns="method", values="final_cov")[list(summ.index)].round(3).to_markdown()]
        (run / "diagnostics" / "sharpness.md").write_text("\n".join(md))
        print("\n".join(md))


def RO_dm(d):
    spec = importlib.util.spec_from_file_location("an", ROOT / "scripts" / "analyze_oecd.py")
    if not hasattr(RO_dm, "m"):
        RO_dm.m = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(RO_dm.m)
    return RO_dm.m.nw_dm(d)[0]


if __name__ == "__main__":
    main(sys.argv[1:])
