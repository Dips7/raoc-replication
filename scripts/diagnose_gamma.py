"""Diagnostic (not pre-registered): price of adaptivity. RA-ACI with expanding window over a γ grid
(γ = 0 is a static split-conformal quantile on latest-vintage scores), against Kuang OT / RA.
Usage: ~/.venvs/raoc/bin/python scripts/diagnose_gamma.py <run_dir> [...] ; writes <run>/diagnostics/gamma.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import diagnose_sharpness as DS  # noqa: E402
from raoc.baselines import BASELINES  # noqa: E402
from raoc.events import ReleaseSchedule, simulate  # noqa: E402

GAMMAS = [0.0, 0.005, 0.01, 0.02, 0.05]
for rd in sys.argv[1:]:
    run = DS.ROOT / rd
    rows = []
    for f in sorted((run / "panels").glob("*_primary.csv")):
        series, area = f.stem.split("_")[:2]
        c = DS.CFG[series]
        P = pd.read_csv(f, index_col=0)
        targets = pd.PeriodIndex(P.index, freq=c["freq"])
        lags = tuple(int(x[1:]) for x in P.columns if x.startswith("v"))
        V = P[[x for x in P.columns if x.startswith("v")]].values
        yhat = P.yhat.values
        T, W = len(targets), c["window"]
        gq = DS.RO.generic_qmax(V, lags, yhat, W)
        def add(name, lo, hi, yh, ai=None):
            row, tg = DS.RO.evaluate(lo, hi, yh, gq, V, targets, 0.1, c, ai)
            ev = tg["eval"].values & np.isfinite(tg.m_mature.values)
            mk = tg.m_mature.values[ev]
            half = len(mk) // 2
            rows.append(dict(unit=f"{series}_{area}", method=name, cov=row["final_coverage"], IS=row["mean_interval_score"],
                             ep_excess=row["ep_excess_miscov"], cov_h1=1 - mk[:half].mean(), cov_h2=1 - mk[half:].mean()))
        for win in ("roll", "exp"):
            for g in GAMMAS:
                r = simulate("ra_aci", ReleaseSchedule(lags), T, lambda t, *_: V[t], alpha_star=0.1, gamma=g,
                             window=W if win == "roll" else 10 ** 6, forecaster=lambda t, j, v: float(yhat[t]))
                add(f"ra_{win}_g{g}", r.lo, r.hi, r.yhat, r.alpha_issue)
        for b in ("kuang_ot", "kuang_ra", "kuang_da"):
            lo, hi = BASELINES[b](V, lags, yhat, 0.1, W)
            add(b, lo, hi, yhat)
    D = pd.DataFrame(rows)
    ot = D[D.method == "kuang_ot"].set_index("unit").IS
    D["IS_ratio_OT"] = D.IS / D.unit.map(ot)
    (run / "diagnostics").mkdir(exist_ok=True)
    D.to_csv(run / "diagnostics" / "gamma.csv", index=False)
    S = D.groupby("method").agg(cov=("cov", "mean"), cov_min=("cov", "min"), cov_max=("cov", "max"),
                                mad_from_nominal=("cov", lambda v: np.mean(np.abs(v - 0.9))),
                                halves_mad=("cov_h1", lambda v: np.nan),
                                IS_ratio_OT=("IS_ratio_OT", "median"), ep_excess=("ep_excess", "mean"))
    hm = D.assign(h=(np.abs(D.cov_h1 - 0.9) + np.abs(D.cov_h2 - 0.9)) / 2).groupby("method").h.mean()
    S["halves_mad"] = hm
    print(f"== {run.name}  (mad = mean |cov - 0.90| over series; halves_mad = same within each half of the sample)")
    print(S.round(3).to_string())
