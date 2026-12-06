"""Exploratory (synthetic only): RA-QT (sym / asym) vs RA-ACI, delayed ACI and Kuang RA/OT.
Writes artifacts/runs/explore_rqt_synthetic/summary.csv. Not part of any pre-registered test."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from raoc.baselines import kuang  # noqa: E402
from raoc.events import ReleaseSchedule, ar_forecaster, simulate  # noqa: E402
from raoc.rqt import simulate_qt  # noqa: E402
from raoc.synthetic import generate, panel_label_fn  # noqa: E402

T, A, W = 600, 0.1, 100
rows = []
for scen in ["stable", "level_shift", "stress"]:
    for rev in ["news", "noise"]:
        for dK in [4, 12]:
            sch = ReleaseSchedule.spread(4, dK)
            for seed in range(20):
                p = generate(T, sch, scen, rev, seed)
                fc = ar_forecaster(0.0, p.params.phi)
                V = p.vintages
                runs = {}
                for m in ["ra_aci", "aci_mature", "aci_first"]:
                    r = simulate(m, sch, T, panel_label_fn(p), alpha_star=A, gamma=0.02, window=W, forecaster=fc)
                    runs[m] = (r.lo, r.hi, r.yhat)
                for m in ["ra_qt", "qt_mature", "qt_first"]:
                    for sides in ["sym", "asym"]:
                        r = simulate_qt(m, sch, T, panel_label_fn(p), alpha_star=A, lr=0.1, burn=W, sides=sides, forecaster=fc)
                        runs[f"{m}_{sides}"] = (r.lo, r.hi, r.yhat)
                yh = runs["ra_aci"][2]
                for b in ["ra", "ot"]:
                    lo, hi = kuang(b, V, sch.lags, yh, A)
                    runs[f"kuang_{b}"] = (lo, hi, yh)
                y = V[:, -1]
                ev = np.arange(T) >= W
                post = ev & (np.arange(T) >= T // 2) & (np.arange(T) < T // 2 + 50)
                for m, (lo, hi, yh) in runs.items():
                    whole = np.isinf(lo) & np.isinf(hi) & (lo < hi)
                    with np.errstate(invalid="ignore"):
                        miss = ~((lo <= y) & (y <= hi))
                    sc = np.abs(y - yh)
                    qm = np.nanmax(sc[:W])
                    los, his = np.where(whole, yh - qm * 2, lo), np.where(whole, yh + qm * 2, hi)
                    isc = (np.maximum(his - los, 0) + (2 / A) * np.maximum(los - y, 0) + (2 / A) * np.maximum(y - his, 0))
                    rows.append(dict(scen=scen, rev=rev, dK=dK, seed=seed, method=m, cov=1 - miss[ev].mean(),
                                     post_excess=miss[post].mean() - A, whole=whole[ev].mean(), IS=isc[ev].mean()))
D = pd.DataFrame(rows)
out = ROOT / "artifacts/runs/explore_rqt_synthetic"
out.mkdir(parents=True, exist_ok=True)
D.to_csv(out / "summary.csv", index=False)
D["IS_rel_OT"] = D.IS / D.set_index(["scen", "rev", "dK", "seed"]).index.map(
    D[D.method == "kuang_ot"].set_index(["scen", "rev", "dK", "seed"]).IS)
S = D.groupby(["scen", "dK", "method"])[["cov", "post_excess", "whole", "IS_rel_OT"]].mean().round(3)
pd.set_option("display.width", 200)
print(S.unstack(0).to_string())
