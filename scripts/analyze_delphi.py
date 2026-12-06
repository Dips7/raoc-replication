"""Protocol v2 analysis (H2 primary, H3a/H3b, H1, descriptives, sensitivity). Writes results.md.
Usage: ~/.venvs/raoc/bin/python scripts/analyze_delphi.py artifacts/runs/delphi_v2_YYYYMMDD
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
_s = importlib.util.spec_from_file_location("an", ROOT / "scripts/analyze_oecd.py")
AN = importlib.util.module_from_spec(_s)
_s.loader.exec_module(AN)

A = 0.10
PRIMARY = {"ra_qt_asym": "lr0.1", "qt_mature_asym": "lr0.1", "qt_first_asym": "lr0.1", "qt_oracle_asym": "lr0.1",
           "ra_qt_sym": "lr0.1", "qt_mature_sym": "lr0.1", "qt_first_sym": "lr0.1", "qt_oracle_sym": "lr0.1",
           "ra_aci": "g0.02", "aci_mature": "g0.02", "aci_first": "g0.02", "oracle": "g0.02",
           "kuang_da": "-", "kuang_ds": "-", "kuang_ra": "-", "kuang_bm": "-", "kuang_ot": "-",
           "agaci": "-", "saocp": "-", "pid": "-"}
SEED = 20261204


def episodes(eps):
    """Map epiweek -> episode id (calendar-defined, protocol v2 §2)."""
    out = pd.Series(index=eps, dtype=object)
    y, w = eps // 100, eps % 100
    for s in range(2013, 2025):
        out[((y == s) & (w >= 48)) | ((y == s + 1) & (w <= 9))] = f"season_{s}/{(s + 1) % 100:02d}"
    out[(eps >= 202011) & (eps <= 202024)] = "covid_2020"
    return out


def unit_table(G, a):
    """Per region x episode: excess final miscoverage and recovery time."""
    rows = []
    for (reg, m), g in G.groupby(["region", "method"]):
        g = g.sort_values("t")
        ep = episodes(g.epiweek.values).values
        roll = pd.Series(g.m_mature.values).rolling(8, min_periods=8).mean().values
        for e in pd.unique(ep[pd.notna(ep)]):
            idx = np.flatnonzero((ep == e) & g["eval"].values & np.isfinite(g.m_mature.values))
            if idx.size < 5:
                continue
            start = idx[0]
            rec = next((t - start - 7 for t in range(start + 7, len(g)) if np.isfinite(roll[t]) and abs(roll[t] - a) <= 0.10), np.nan)
            rows.append(dict(region=reg, method=m, episode=e, excess=g.m_mature.values[idx].mean() - a, recovery=rec,
                             n=idx.size))
    return pd.DataFrame(rows)


def h2_pair(U, ra, dl):
    w = U.pivot_table(index=["region", "episode"], columns="method", values="excess")
    d = (w[dl] - w[ra]).dropna()
    pos, n = int((d > 0).sum()), int((d != 0).sum())
    p = AN.binom_sf(pos, n) if n else np.nan
    rng = np.random.default_rng(SEED)
    eps = d.index.get_level_values("episode").unique().values
    by = {e: d.xs(e, level="episode").values for e in eps}
    boots = []
    for _ in range(10000):
        smp = rng.choice(eps, eps.size)
        boots.append(np.concatenate([by[e] for e in smp]).mean())
    return dict(pos=pos, n=n, p=p, mean=d.mean(), lb=np.percentile(boots, 5),
                ci=tuple(np.percentile(boots, [2.5, 97.5])), d=d)


def dm_regions(G, m, ref):
    rows = []
    for reg, g in G[G["eval"]].groupby("region"):
        piv = g.pivot_table(index="t", columns="method", values="interval_score")
        d = (piv[m] - piv[ref]).dropna()
        z, n, L = AN.nw_dm(d.values)
        rows.append(dict(region=reg, IS_m=piv[m].mean(), IS_ref=piv[ref].mean(), ratio=piv[m].mean() / piv[ref].mean(),
                         dm_z=z, p=2 * AN.norm_sf(abs(z)), n=n))
    R = pd.DataFrame(rows).set_index("region")
    R["p_holm"] = AN.holm(R.p.values)
    return R


def select(TG, span="primary", alpha=A, settings=None):
    settings = settings or PRIMARY
    g = TG[(TG.span == span) & (TG.alpha == alpha)]
    keep = np.zeros(len(g), bool)
    for m, s in settings.items():
        keep |= ((g.method == m) & (g.setting == s)).values
    return g[keep]


def main(rd):
    run = ROOT / rd
    TG = pd.read_csv(run / "targets.csv.gz")
    G = select(TG)
    md = [f"# Protocol v2 results: Delphi FluView wILI ({run.name})\n",
          "Primary: RA-QT asym (lr 0.1), co-primary RA-ACI (γ 0.02); α* = 0.10; mature = lag 12; window 156 weeks.\n"]
    U = unit_table(G, A)

    # ---- H2
    md.append("## H2 (primary): post-onset excess final miscoverage, delayed − RA (positive favours RA)\n")
    res = {k: h2_pair(U, ra, dl) for k, (ra, dl) in
           {"(a) RA-QT asym vs delayed QT asym": ("ra_qt_asym", "qt_mature_asym"),
            "(b) RA-ACI vs delayed ACI": ("ra_aci", "aci_mature")}.items()}
    ph = AN.holm(np.array([r["p"] for r in res.values()]))
    rows = []
    for (k, r), p_h in zip(res.items(), ph):
        ok = p_h < 0.05 and r["lb"] > 0
        rows.append(dict(comparison=k, RA_lower=f"{r['pos']}/{r['n']}", sign_p=r["p"], holm_p=p_h, mean_diff=r["mean"],
                         boot_lb_95=r["lb"], boot_ci=f"{r['ci'][0]:.3f} to {r['ci'][1]:.3f}",
                         verdict="SUPPORTED" if ok else "NOT SUPPORTED"))
    md.append(pd.DataFrame(rows).round(4).to_markdown(index=False))
    md.append("\nUnits = region × episode (12 high-season windows, epiweeks 48–9, plus COVID onset 2020-11..24); "
              "bootstrap resamples episodes (all regions together), 10,000 draws.\n")
    ep_tab = U[U.method.isin(["ra_qt_asym", "qt_mature_asym", "ra_aci", "aci_mature", "kuang_ot"])].pivot_table(
        index="episode", columns="method", values="excess")
    md += ["\nMean excess miscoverage by episode (over regions):\n", ep_tab.round(3).to_markdown()]

    # ---- H3
    for name, m, ref, rule in [("H3a: RA-QT asym vs Kuang OT", "ra_qt_asym", "kuang_ot", "le1"),
                               ("H3b: RA-QT asym vs delayed QT asym", "ra_qt_asym", "qt_mature_asym", "lt1")]:
        R = dm_regions(G, m, ref)
        worse = int(((R.p_holm < 0.05) & (R.dm_z > 0)).sum())
        better = int(((R.p_holm < 0.05) & (R.dm_z < 0)).sum())
        med = R.ratio.median()
        ok = worse == 0 and (med <= 1 if rule == "le1" else med < 1)
        md += [f"\n## {name} (interval score vs mature value; ratio < 1 favours RA-QT)\n", R.round(3).to_markdown(),
               f"\nMedian ratio {med:.3f}; RA-QT significantly worse (Holm) in {worse}, better in {better} of {len(R)} regions. "
               f"Criterion ({'median ≤ 1' if rule == 'le1' else 'median < 1'} and none worse): **{'SUPPORTED' if ok else 'NOT SUPPORTED'}**.\n"]

    # ---- H1
    rows = []
    for reg, g in G[G.method == "qt_first_asym"].groupby("region"):
        lab, t1, tK = AN.ms_classify(g.assign(eval=g["eval"]))
        ev = g[g["eval"]]
        cov = 1 - ev.m_mature.mean()
        rows.append(dict(region=reg, label=lab, t_R_on_Y1=t1, t_R_on_YK=tK, first_release_cov=1 - ev.m_first.mean(),
                         final_cov=cov, net_crossing=(ev.m_mature - ev.m_first).mean(),
                         predicted="under" if lab == "news" else "over", observed="under" if cov < 1 - A else "over"))
    H1 = pd.DataFrame(rows).set_index("region")
    agree = int((H1.predicted == H1.observed).sum())
    md += ["\n## H1: sign of first-release QT asym's final-vintage gap vs Mankiw–Shapiro label\n", H1.round(3).to_markdown(),
           f"\nPredicted direction matched in **{agree} of {len(H1)}** regions; one-sided binomial p = {AN.binom_sf(agree, len(H1)):.4f}.\n"]

    # ---- all methods
    rows = []
    ot = G[(G.method == "kuang_ot") & G["eval"]].groupby("region").interval_score.mean()
    for m in PRIMARY:
        g = G[(G.method == m) & G["eval"]]
        cov = g.groupby("region").m_mature.apply(lambda x: 1 - x.mean())
        isr = g.groupby("region").interval_score.mean() / ot
        u = U[U.method == m]
        rows.append(dict(method=m, final_cov=cov.mean(), worst_region=cov.min(), mean_abs_dev=(cov - (1 - A)).abs().mean(),
                         first_cov=1 - g.m_first.mean(), whole=g.whole.mean(), empty=g["empty"].mean(),
                         median_width=float(np.nanmedian((g.hi - g.lo)[~g.whole.astype(bool) & ~g["empty"].astype(bool)])),
                         IS_ratio_OT_median=isr.median(), episode_excess=u.excess.mean(), recovery=u.recovery.mean()))
    md += ["\n## All methods (primary setting; descriptive)\n", pd.DataFrame(rows).round(3).to_markdown(index=False)]

    # ---- revision size
    rows = []
    for f in sorted((run / "panels").glob("*_primary.csv")):
        P = pd.read_csv(f)
        r = ((P.lag12 - P.lag0) / P.lag0).replace([np.inf, -np.inf], np.nan).dropna()
        rows.append(dict(region=f.stem.split("_")[0], n=r.size, median=r.median(), mean=r.mean(), share_up=(r > 0).mean(),
                         p10=r.quantile(.1), p90=r.quantile(.9), median_abs=r.abs().median()))
    md += ["\n## Revision size: (lag 12 − lag 0) / lag 0 (descriptive check of the critique's claim)\n",
           pd.DataFrame(rows).round(3).to_markdown(index=False)]

    # ---- sensitivity
    sens = [("α* = 0.20", dict(span="primary", alpha=0.2, settings={"ra_qt_asym": "lr0.1", "qt_mature_asym": "lr0.1",
                                                                     "ra_aci": "g0.02", "aci_mature": "g0.02"})),
            ("mature lag 26", dict(span="long", alpha=A, settings={"ra_qt_asym": "lr0.1", "qt_mature_asym": "lr0.1",
                                                                  "ra_aci": "g0.02", "aci_mature": "g0.02"})),
            ("lr 0.05 / γ 0.01", dict(span="primary", alpha=A, settings={"ra_qt_asym": "lr0.05", "qt_mature_asym": "lr0.05",
                                                                        "ra_aci": "g0.01", "aci_mature": "g0.01"})),
            ("lr 0.2 / γ 0.05", dict(span="primary", alpha=A, settings={"ra_qt_asym": "lr0.2", "qt_mature_asym": "lr0.2",
                                                                       "ra_aci": "g0.05", "aci_mature": "g0.05"})),
            ("symmetric QT", dict(span="primary", alpha=A, settings={"ra_qt_sym": "lr0.1", "qt_mature_sym": "lr0.1",
                                                                    "ra_aci": "g0.02", "aci_mature": "g0.02"}))]
    rows = []
    for name, kw in sens:
        a = kw["alpha"]
        Gs = select(TG, kw["span"], a, kw["settings"])
        Us = unit_table(Gs, a)
        qra, qdl = [m for m in kw["settings"] if m.startswith(("ra_qt", "qt_"))]
        for lab, (ra, dl) in {"QT": (qra, qdl), "ACI": ("ra_aci", "aci_mature")}.items():
            r = h2_pair(Us, ra, dl)
            cv = Gs[Gs["eval"]].groupby("method").m_mature.apply(lambda x: 1 - x.mean())
            rows.append(dict(setting=name, family=lab, RA_lower=f"{r['pos']}/{r['n']}", mean_diff=r["mean"], sign_p=r["p"],
                             cov_RA=cv[ra], cov_delayed=cv[dl]))
    md += ["\n## Sensitivity (reported, not tested)\n", pd.DataFrame(rows).round(3).to_markdown(index=False)]
    (run / "results.md").write_text("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main(sys.argv[1])
