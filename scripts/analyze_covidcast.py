"""Protocol v3 Study A analysis: H5 + H2 (primary family, Holm), H3a/H3b, descriptives, sensitivity.
Usage: ~/.venvs/raoc/bin/python scripts/analyze_covidcast.py artifacts/runs/covidcast_v3_YYYYMMDD
Reads targets/<state>.csv.gz selectively (usecols + row filter) to bound memory. Writes results.md.
"""
from __future__ import annotations

import importlib.util
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parents[1]
_s = importlib.util.spec_from_file_location("an", ROOT / "scripts/analyze_oecd.py")
AN = importlib.util.module_from_spec(_s)
_s.loader.exec_module(AN)

A = 0.10
SEED = 20261204
ROLL = 28                    # recovery: days until rolling 28-day final coverage is within +-10 pp
EPISODES = {"winter_2020": (20201101, 20210115), "delta": (20210701, 20210915), "omicron_ba1": (20211201, 20220131),
            "ba5": (20220615, 20220815), "winter_2022_23": (20221115, 20230115),
            "winter_2023_24": (20231201, 20240131), "winter_2024_25": (20241201, 20250131),
            "winter_2025_26": (20251201, 20260131)}
PRIMARY = {"ra_qt_asym": "lr0.1", "qt_mature_asym": "lr0.1", "qt_first_asym": "lr0.1", "qt_oracle_asym": "lr0.1",
           "ra_qt_sym": "lr0.1", "qt_mature_sym": "lr0.1", "qt_first_sym": "lr0.1", "qt_oracle_sym": "lr0.1",
           "ra_aci": "g0.02", "aci_mature": "g0.02", "aci_first": "g0.02", "oracle": "g0.02",
           "kuang_da": "-", "kuang_ds": "-", "kuang_ra": "-", "kuang_bm": "-", "kuang_ot": "-",
           "agaci": "-", "saocp": "-", "pid": "-"}
FAM = {"QT": ("ra_qt_asym", "qt_first_asym", "qt_mature_asym"), "ACI": ("ra_aci", "aci_first", "aci_mature")}
SENS = {
    "alpha 0.20": ("primary", 0.2, {"ra_qt_asym": "lr0.1", "qt_first_asym": "lr0.1", "qt_mature_asym": "lr0.1",
                                    "ra_aci": "g0.02", "aci_first": "g0.02", "aci_mature": "g0.02"}),
    "mature lag 42": ("mature42", 0.1, {"ra_qt_asym": "lr0.1", "qt_first_asym": "lr0.1", "qt_mature_asym": "lr0.1",
                                        "ra_aci": "g0.02", "aci_first": "g0.02", "aci_mature": "g0.02"}),
    "lr 0.05 / g 0.01": ("primary", 0.1, {"ra_qt_asym": "lr0.05", "qt_first_asym": "lr0.05",
                                          "qt_mature_asym": "lr0.05", "ra_aci": "g0.01", "aci_first": "g0.01",
                                          "aci_mature": "g0.01"}),
    "lr 0.2 / g 0.05": ("primary", 0.1, {"ra_qt_asym": "lr0.2", "qt_first_asym": "lr0.2", "qt_mature_asym": "lr0.2",
                                         "ra_aci": "g0.05", "aci_first": "g0.05", "aci_mature": "g0.05"}),
    "symmetric QT": ("primary", 0.1, {"ra_qt_sym": "lr0.1", "qt_first_sym": "lr0.1", "qt_mature_sym": "lr0.1",
                                      "ra_aci": "g0.02", "aci_first": "g0.02", "aci_mature": "g0.02"}),
}
COLS = ["day", "t", "eval", "lo", "hi", "y_first", "y_mature", "m_first", "m_mature", "interval_score", "whole",
        "empty", "state", "span", "method", "setting", "alpha"]
DT = {"day": "int32", "t": "int32", "m_first": "float32", "m_mature": "float32", "interval_score": "float64",
      "lo": "float64", "hi": "float64", "y_first": "float32", "y_mature": "float32"}


def load(run, keys):
    """Rows whose (span, alpha, method, setting) is in keys, from every state file."""
    out = []
    for f in sorted((run / "targets").glob("*.csv.gz")):
        d = pd.read_csv(f, usecols=COLS, dtype=DT)
        d["alpha"] = d.alpha.round(2)
        k = pd.MultiIndex.from_frame(d[["span", "alpha", "method", "setting"]])
        out.append(d[k.isin(list(keys))])
    G = pd.concat(out, ignore_index=True)
    for c in ("eval", "whole", "empty"):
        G[c] = G[c].astype(str).str.lower().eq("true")
    return G


def episode_of(days):
    ep = np.full(days.shape, None, dtype=object)
    for name, (a, b) in EPISODES.items():
        ep[(days >= a) & (days <= b)] = name
    return ep


def unit_table(G, a):
    rows = []
    for (st, m), g in G.groupby(["state", "method"]):
        g = g.sort_values("t")
        ep = episode_of(g.day.values)
        mm = g.m_mature.values.astype(float)
        roll = pd.Series(mm).rolling(ROLL, min_periods=ROLL // 2).mean().values
        ev = g["eval"].values
        for e in EPISODES:
            idx = np.flatnonzero((ep == e) & ev & np.isfinite(mm))
            if idx.size < 5:
                continue
            s0 = idx[0]
            rec = next((t - s0 - ROLL + 1 for t in range(s0 + ROLL - 1, len(g))
                        if np.isfinite(roll[t]) and abs(roll[t] - a) <= 0.10), np.nan)
            rows.append(dict(state=st, method=m, episode=e, excess=mm[idx].mean() - a, recovery=rec, n=idx.size))
    return pd.DataFrame(rows)


def coverage_by_state(G):
    ev = G[G["eval"]]
    return ev.groupby(["method", "state"]).m_mature.apply(lambda x: 1 - x.mean()).unstack(0)


def h5(cov, ra, first):
    d = ((cov[first] - 0.9).abs() - (cov[ra] - 0.9).abs()).dropna()     # positive favours RA
    pos, n = int((d > 0).sum()), int((d != 0).sum())
    p = AN.binom_sf(pos, n) if n else np.nan
    w = wilcoxon(d[d != 0], alternative="greater").pvalue if n > 0 else np.nan
    return dict(pos=pos, n=n, p=p, wilcoxon_p=w, mean=d.mean(), median=d.median())


def h2(U, ra, dl, draws=10000):
    w = U.pivot_table(index=["state", "episode"], columns="method", values="excess")
    d = (w[dl] - w[ra]).dropna()
    pos, n = int((d > 0).sum()), int((d != 0).sum())
    p = AN.binom_sf(pos, n) if n else np.nan
    rng = np.random.default_rng(SEED)
    eps = d.index.get_level_values("episode").unique().values
    by = {e: d.xs(e, level="episode").values for e in eps}
    boots = [np.concatenate([by[e] for e in rng.choice(eps, eps.size)]).mean() for _ in range(draws)]
    return dict(pos=pos, n=n, p=p, mean=d.mean(), lb=np.percentile(boots, 5), ci=tuple(np.percentile(boots, [2.5, 97.5])))


def nw_dm(d, min_lag=14):
    d = np.asarray(d, float)
    d = d[np.isfinite(d)]
    n = d.size
    L = max(min_lag, int(np.floor(4 * (n / 100) ** (2 / 9))))
    u = d - d.mean()
    v = np.sum(u * u) / n
    for l in range(1, L + 1):
        v += 2 * (1 - l / (L + 1)) * np.sum(u[l:] * u[:-l]) / n
    return d.mean() / math.sqrt(v / n), n, L


def dm_states(G, m, ref):
    rows = []
    for st, g in G[G["eval"]].groupby("state"):
        piv = g.pivot_table(index="t", columns="method", values="interval_score")
        d = (piv[m] - piv[ref]).dropna()
        z, n, L = nw_dm(d.values)
        rows.append(dict(state=st, IS_m=piv[m].mean(), IS_ref=piv[ref].mean(), ratio=piv[m].mean() / piv[ref].mean(),
                         dm_z=z, p=2 * AN.norm_sf(abs(z)), n=n, nw_lag=L))
    R = pd.DataFrame(rows).set_index("state")
    R["p_holm"] = AN.holm(R.p.values)
    return R


def main(rd):
    run = ROOT / rd
    keys = {("primary", A, m, s) for m, s in PRIMARY.items()}
    for span, a, sett in SENS.values():
        keys |= {(span, a, m, s) for m, s in sett.items()}
    ALL = load(run, keys)
    G = ALL[(ALL.span == "primary") & (ALL.alpha == A)]
    G = G[[PRIMARY.get(m) == s for m, s in zip(G.method, G.setting)]]
    md = [f"# Protocol v3 Study A results: doctor-visits/smoothed_adj_cli ({run.name})\n",
          f"States: {G.state.nunique()}; evaluation days per state: {int(G[G.method == 'ra_qt_asym']['eval'].sum() / max(1, G.state.nunique()))}. "
          "Primary RA-QT asym (lr 0.1), co-primary RA-ACI (g 0.02); alpha 0.10; mature lag 56; window 180 days.\n"]
    cov = coverage_by_state(G)
    U = unit_table(G, A)

    # ---- primary family
    r5 = {f"H5{x}": h5(cov, FAM[f][0], FAM[f][1]) for x, f in (("a", "QT"), ("b", "ACI"))}
    r2 = {f"H2{x}": h2(U, FAM[f][0], FAM[f][2]) for x, f in (("a", "QT"), ("b", "ACI"))}
    ph = AN.holm(np.array([r5["H5a"]["p"], r5["H5b"]["p"], r2["H2a"]["p"], r2["H2b"]["p"]]))
    md.append("## Primary family (Holm across H5a, H5b, H2a, H2b)\n")
    rows = []
    for (k, r), p_h in zip(list(r5.items()) + list(r2.items()), ph):
        is5 = k.startswith("H5")
        ok = p_h < 0.05 if is5 else (p_h < 0.05 and r["lb"] > 0)
        rows.append(dict(hypothesis=k, comparison=("RA vs first-release, |cov-0.90| per state" if is5 else
                                                     "delayed - RA episode excess miscoverage"),
                         family="QT asym" if k.endswith("a") else "ACI", RA_better=f"{r['pos']}/{r['n']}",
                         sign_p=r["p"], holm_p=p_h, mean_diff=r["mean"],
                         extra=(f"wilcoxon p={r['wilcoxon_p']:.4f}; median={r['median']:.4f}" if is5 else
                                f"boot LB95={r['lb']:.4f}; CI {r['ci'][0]:.3f} to {r['ci'][1]:.3f}"),
                         verdict="SUPPORTED" if ok else "NOT SUPPORTED"))
    md.append(pd.DataFrame(rows).round(4).to_markdown(index=False))
    md.append("\nH5 units = states (positive = RA closer to 0.90). H2 units = state x episode; the bootstrap "
              "resamples episodes with all their states (10,000 draws, seed 20261204).\n")
    md += ["\nPer-state final coverage (primary methods):\n",
           cov[["ra_qt_asym", "qt_first_asym", "qt_mature_asym", "ra_aci", "aci_first", "aci_mature", "kuang_ot"]]
           .round(3).to_markdown()]
    md += ["\nMean excess miscoverage by episode (over states):\n",
           U[U.method.isin(["ra_qt_asym", "qt_first_asym", "qt_mature_asym", "ra_aci", "aci_first", "aci_mature",
                            "kuang_ot"])].pivot_table(index="episode", columns="method", values="excess")
           .round(3).to_markdown()]

    # ---- H3
    for name, m, ref, rule in [("H3a: RA-QT asym vs Kuang OT", "ra_qt_asym", "kuang_ot", "le1"),
                               ("H3b: RA-QT asym vs delayed QT asym", "ra_qt_asym", "qt_mature_asym", "lt1")]:
        R = dm_states(G, m, ref)
        worse = int(((R.p_holm < 0.05) & (R.dm_z > 0)).sum())
        better = int(((R.p_holm < 0.05) & (R.dm_z < 0)).sum())
        med = R.ratio.median()
        ok = worse == 0 and (med <= 1 if rule == "le1" else med < 1)
        md += [f"\n## {name} (secondary; interval score vs mature value; NW lag >= 14)\n", R.round(3).to_markdown(),
               f"\nMedian ratio {med:.3f}; significantly worse (Holm) in {worse}, better in {better} of {len(R)} states. "
               f"Criterion: **{'SUPPORTED' if ok else 'NOT SUPPORTED'}**.\n"]

    # ---- all methods
    rows = []
    ot = G[(G.method == "kuang_ot") & G["eval"]].groupby("state").interval_score.mean()
    for m in PRIMARY:
        g = G[(G.method == m) & G["eval"]]
        c = cov[m]
        isr = g.groupby("state").interval_score.mean() / ot
        u = U[U.method == m]
        wmask = ~g.whole & ~g["empty"]
        rows.append(dict(method=m, final_cov=c.mean(), worst_state=c.min(), mean_abs_dev=(c - 0.9).abs().mean(),
                         first_cov=1 - g.m_first.mean(), whole=g.whole.mean(), empty=g["empty"].mean(),
                         median_width=float(np.nanmedian((g.hi - g.lo)[wmask])), IS_ratio_OT_median=isr.median(),
                         episode_excess=u.excess.mean(), recovery_days=u.recovery.mean()))
    md += ["\n## All methods (primary setting; descriptive)\n", pd.DataFrame(rows).round(3).to_markdown(index=False)]

    # ---- revision size + availability flags
    rows = []
    for f in sorted((run / "panels").glob("*_primary.csv.gz")):
        P = pd.read_csv(f)
        P = P[P.day >= int(G[G["eval"]].day.min())]
        r = ((P.lag56 - P.lag4) / P.lag4).replace([np.inf, -np.inf], np.nan).dropna()
        rows.append(dict(state=f.name.split("_")[0], n=r.size, median=r.median(), mean=r.mean(), share_up=(r > 0).mean(),
                         p10=r.quantile(.1), p90=r.quantile(.9), median_abs=r.abs().median(),
                         first_avail=P.lag4.notna().mean(), mature_avail=P.lag56.notna().mean()))
    RV = pd.DataFrame(rows)
    small = RV.median_abs.median() < 0.05
    md += ["\n## Revision size: (lag 56 - lag 4) / lag 4, evaluation days (descriptive)\n", RV.round(3).to_markdown(index=False),
           f"\nMedian over states of the median |revision|: {RV.median_abs.median():.3f}. "
           f"Small-backfill flag (< 5%, protocol v3 section 5): **{'YES' if small else 'NO'}**. "
           f"Thinnest first-vintage availability: {RV.loc[RV.first_avail.idxmin(), 'state']} ({RV.first_avail.min():.3f}).\n"]

    # ---- sensitivity
    rows = []
    for name, (span, a, sett) in list(SENS.items()) + [("subperiod 2020-10-31..2023-06-30", ("primary", A, None))]:
        if sett is None:
            Gs = G[G.day <= 20230630]
            fams = {"QT": FAM["QT"], "ACI": FAM["ACI"]}
        else:
            Gs = ALL[(ALL.span == span) & (ALL.alpha == a)]
            Gs = Gs[[sett.get(m) == s for m, s in zip(Gs.method, Gs.setting)]]
            qt = [m for m in sett if "qt" in m]
            fams = {"QT": (next(m for m in qt if m.startswith("ra_")), next(m for m in qt if "first" in m),
                           next(m for m in qt if "mature" in m)), "ACI": FAM["ACI"]}
        cs, Us = coverage_by_state(Gs), unit_table(Gs, a)
        for lab, (ra, fi, dl) in fams.items():
            x5, x2 = h5(cs, ra, fi), h2(Us, ra, dl, draws=2000)
            rows.append(dict(setting=name, family=lab, H5_RA_better=f"{x5['pos']}/{x5['n']}", H5_p=x5["p"],
                             H2_RA_better=f"{x2['pos']}/{x2['n']}", H2_p=x2["p"], H2_mean=x2["mean"],
                             cov_RA=cs[ra].mean(), cov_first=cs[fi].mean(), cov_delayed=cs[dl].mean()))
    md += ["\n## Sensitivity (reported, not tested; bootstrap not used)\n", pd.DataFrame(rows).round(3).to_markdown(index=False)]
    (run / "results.md").write_text("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main(sys.argv[1])
