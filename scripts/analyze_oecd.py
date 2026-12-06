"""Pre-registered tests and tables for an OECD run directory (protocol.md §3, Amendment 1).

Usage: ~/.venvs/raoc/bin/python scripts/analyze_oecd.py artifacts/runs/oecd_20261204b
Writes results.md and figures/ into the run directory.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
PRIMARY = dict(span="primary", step="const_0.02", alpha=0.10)
MAIN = ["aci_first", "aci_mature", "ra_aci", "oracle"]
LABEL = {"aci_first": "ACI first release", "aci_mature": "Delayed ACI (mature)", "ra_aci": "RA-ACI",
         "oracle": "Oracle (ex post)", "ra_aci_buffer": "RA-ACI + buffer", "ra_aci_regime": "RA-ACI regime",
         "kuang_da": "Kuang DA", "kuang_ds": "Kuang DS", "kuang_ra": "Kuang RA", "kuang_bm": "Kuang BM",
         "kuang_ot": "Kuang OT", "agaci": "AgACI", "saocp": "SAOCP", "pid": "Conformal PID"}
BASE = ["kuang_da", "kuang_ds", "kuang_ra", "kuang_bm", "kuang_ot", "agaci", "saocp", "pid"]
COLOR = {"aci_first": "#b0b0b0", "aci_mature": "#d08c3c", "ra_aci": "#2f6db3", "oracle": "#333333"}


def binom_sf(k, n, p=0.5):
    """P(X >= k) for X ~ Bin(n, p)."""
    return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k, n + 1))


def norm_sf(z):
    return 0.5 * math.erfc(z / math.sqrt(2))


def nw_dm(d):
    d = np.asarray(d, float)
    d = d[np.isfinite(d)]
    n = d.size
    L = int(np.floor(4 * (n / 100) ** (2 / 9)))
    u = d - d.mean()
    v = np.sum(u * u) / n
    for l in range(1, L + 1):
        v += 2 * (1 - l / (L + 1)) * np.sum(u[l:] * u[:-l]) / n
    return d.mean() / math.sqrt(v / n), n, L


def holm(ps):
    ps = np.asarray(ps)
    order = np.argsort(ps)
    adj = np.empty_like(ps)
    m = len(ps)
    run = 0.0
    for r, i in enumerate(order):
        run = max(run, min(1.0, (m - r) * ps[i]))
        adj[i] = run
    return adj


def ms_classify(tg):
    """Mankiw–Shapiro on burn-in targets (Amendment 1, item 9)."""
    b = tg[~tg["eval"]].dropna(subset=["y_first", "y_mature"])
    R = b.y_mature - b.y_first

    def tstat(x):
        X = np.column_stack([np.ones(len(x)), x])
        beta, *_ = np.linalg.lstsq(X, R.values, rcond=None)
        res = R.values - X @ beta
        s2 = res @ res / (len(x) - 2)
        se = math.sqrt(s2 * np.linalg.inv(X.T @ X)[1, 1])
        return beta[1] / se

    t1, tK = tstat(b.y_first.values), tstat(b.y_mature.values)
    return ("news" if abs(t1) < abs(tK) else "noise"), t1, tK


def main(run_dir):
    run = ROOT / run_dir
    R = pd.read_csv(run / "runs.csv")
    TG = pd.read_csv(run / "targets.csv.gz")
    (run / "figures").mkdir(exist_ok=True)
    has_base = R.method.isin(BASE).any()
    us = R.area.nunique() == 1 and R.series.nunique() > 2
    title = "US Tier 1 (OECD vintages, Deviation 3)" if us else "OECD G7"
    md = [f"# {title} results ({run.name})\n",
          "Primary setting: mature = 4 quarters / 12 months after first release, constant γ = 0.02, α* = 0.10. "
          + ("Baselines: first-release ACI, delayed ACI, ex-post oracle, Kuang DA/DS/RA/BM/OT, AgACI, SAOCP, "
             "conformal PID (reimplementations, Deviation 2).\n" if has_base else
             "Baselines available: first-release ACI, delayed ACI, ex-post oracle.\n")]
    # baselines do not use gamma; attach them to every step so per-step tables include them
    if has_base:
        B = R[R.method.isin(BASE)]
        R = pd.concat([R[~R.method.isin(BASE)]] + [B.assign(step=st) for st in R.step.unique() if st != "-"])
        TG = pd.concat([TG[~TG.method.isin(BASE)]] + [TG[TG.method.isin(BASE)].assign(step=st)
                                                      for st in TG.step.unique() if st != "-"])
    P = R.query("span == @PRIMARY['span'] and step == @PRIMARY['step'] and alpha == @PRIMARY['alpha']")
    P = P.assign(unit=P.series + "_" + P.area)
    PH = P
    if "ep2_excess_miscov" in P:
        x = P[P.ep2_excess_miscov.notna()]
        PH = pd.concat([P, x.assign(unit=x.unit + "_" + x.ep2.astype(str), ep_excess_miscov=x.ep2_excess_miscov,
                                    ep_recovery=x.ep2_recovery)])

    # ---- H2 (primary)
    w = PH.pivot(index="unit", columns="method", values="ep_excess_miscov")
    diff = (w.aci_mature - w.ra_aci).dropna()
    pos, n = int((diff > 0).sum()), int((diff != 0).sum())
    p_sign = binom_sf(pos, n) if n else float("nan")
    rng = np.random.default_rng(20261204)
    boots = [rng.choice(diff.values, diff.size).mean() for _ in range(10000)]
    lo, hi = np.percentile(boots, [5, 100])  # one-sided 95%
    lo2, hi2 = np.percentile(boots, [2.5, 97.5])
    md.append("## H2 (primary): excess final miscoverage after the stress episode (first 8 quarters / 24 months)\n")
    tab = w[MAIN].copy()
    tab.columns = [LABEL[c] for c in MAIN]
    tab["Delayed − RA"] = w.aci_mature - w.ra_aci
    md.append(tab.round(3).to_markdown())
    verdict = "SUPPORTED" if (p_sign < 0.05 and lo > 0) else "NOT SUPPORTED"
    md.append(f"\nRA-ACI lower in **{pos} of {n}** units (ties excluded); one-sided sign test p = {p_sign:.4f}. "
              f"Mean difference {diff.mean():.3f} (unit bootstrap 95% CI {lo2:.3f} to {hi2:.3f}; one-sided lower bound {lo:.3f}). "
              f"Pre-registered criterion (p < 0.05 and CI excluding 0): **{verdict}**.\n")

    # ---- H1
    rows = []
    for unit, g in TG.query("method == 'aci_first' and step == 'const_0.02' and alpha == 0.1").groupby(["series", "area"]):
        lab, t1, tK = ms_classify(g)
        pr = P[(P.series == unit[0]) & (P.area == unit[1]) & (P.method == "aci_first")].iloc[0]
        under = pr.final_coverage < 0.90
        rows.append(dict(unit=f"{unit[0]}_{unit[1]}", label=lab, t_R_on_Y1=t1, t_R_on_YK=tK,
                         first_release_cov=pr.first_coverage, final_cov=pr.final_coverage,
                         net_crossing=pr.net_crossing,
                         predicted="under" if lab == "news" else "over",
                         observed="under" if under else "over"))
    h1 = pd.DataFrame(rows).set_index("unit")
    agree = int((h1.predicted == h1.observed).sum())
    p_h1 = binom_sf(agree, len(h1))
    md.append("## H1: direction of first-release ACI's final-vintage gap vs Mankiw–Shapiro label\n")
    md.append(h1.round(3).to_markdown())
    md.append(f"\nPredicted direction matched in **{agree} of {len(h1)}** series; one-sided binomial p = {p_h1:.4f}.\n")

    # ---- H3
    rows = []
    for (s, a), g in TG.query("step == 'const_0.02' and alpha == 0.1 and eval").groupby(["series", "area"]):
        piv = g.pivot(index="target", columns="method", values="interval_score")
        d = (piv.aci_mature - piv.ra_aci).dropna()
        z, nn, L = nw_dm(d)
        rows.append(dict(unit=f"{s}_{a}", mean_IS_delayed=piv.aci_mature.mean(), mean_IS_ra=piv.ra_aci.mean(),
                         mean_diff=d.mean(), dm_z=z, p_two_sided=2 * norm_sf(abs(z)), n=nn, nw_lag=L))
    h3 = pd.DataFrame(rows).set_index("unit")
    h3["p_holm"] = holm(h3.p_two_sided.values)
    md.append("## H3: interval score vs mature value, delayed ACI − RA-ACI (positive favours RA-ACI)\n")
    md.append(h3.round(3).to_markdown())
    md.append(f"\nRA-ACI lower mean score in {int((h3.mean_diff > 0).sum())} of {len(h3)} series; "
              f"median per-series difference {h3.mean_diff.median():.3f}. "
              f"Significant after Holm (5%): RA better in {int(((h3.p_holm < 0.05) & (h3.dm_z > 0)).sum())}, "
              f"worse in {int(((h3.p_holm < 0.05) & (h3.dm_z < 0)).sum())}.\n")

    # ---- coverage and other metrics
    md.append("## Coverage and interval diagnostics (primary setting, mean over series)\n")
    agg = P.groupby(["series", "method"])[["final_coverage", "first_coverage", "whole_line_share",
                                           "median_width", "mean_interval_score", "ep_recovery"]].mean()
    md.append(agg.round(3).to_markdown())
    md.append("\n## Final-vintage coverage by series (primary setting)\n")
    fc = P.pivot(index="unit", columns="method", values="final_coverage")[[m for m in LABEL if m in set(P.method)]]
    fc.columns = [LABEL[c] for c in fc.columns]
    md.append(fc.round(3).to_markdown())

    # ---- sensitivity
    md.append("\n## Sensitivity: H2 mean difference and final coverage by setting\n")
    srows = []
    for (span, step, a), g in R.groupby(["span", "step", "alpha"]):
        g = g.assign(unit=g.series + "_" + g.area)
        if "ep2_excess_miscov" in g:
            x = g[g.ep2_excess_miscov.notna()]
            g = pd.concat([g, x.assign(unit=x.unit + "_" + x.ep2.astype(str), ep_excess_miscov=x.ep2_excess_miscov,
                                       final_coverage=np.nan, step=step)])
        ww = g.pivot(index="unit", columns="method", values="ep_excess_miscov")
        if "aci_mature" not in ww or "ra_aci" not in ww:
            continue
        dd = (ww.aci_mature - ww.ra_aci).dropna()
        cov = g.dropna(subset=["final_coverage"]).pivot(index="unit", columns="method", values="final_coverage")
        srows.append(dict(span=span, step=step, alpha=a, ra_lower=f"{int((dd > 0).sum())}/{len(dd)}",
                          mean_diff=dd.mean(), cov_ra=cov.ra_aci.mean(), cov_delayed=cov.aci_mature.mean(),
                          cov_first=cov.aci_first.mean(), nominal=1 - a))
    md.append(pd.DataFrame(srows).round(3).to_markdown(index=False))

    # ---- figure: 2020 episode paths for two units
    fig, axes = plt.subplots(2, 2, figsize=(9, 5.5), sharex="col")
    for col, (s, a, ep) in enumerate([("gdp", "USA", "2020Q1"), ("emp", "USA", "2020-01") if us else ("ip", "DEU", "2020-01")]):
        g = TG.query("series == @s and area == @a and step == 'const_0.02' and alpha == 0.1")
        for m in MAIN:
            gm = g[g.method == m].reset_index(drop=True)
            x = pd.PeriodIndex(gm.target, freq="Q" if s == "gdp" else "M").to_timestamp()
            axes[0, col].plot(x, gm.alpha_issue, color=COLOR[m], lw=1.2, label=LABEL[m])
            axes[1, col].plot(x, 1 - gm.m_mature.rolling(8 if s == "gdp" else 12).mean(), color=COLOR[m], lw=1.2)
        for ax in axes[:, col]:
            ax.axvline(pd.Period(ep, "Q" if s == "gdp" else "M").to_timestamp(), color="red", ls=":", lw=0.8)
            ax.set_xlim(pd.Timestamp("2017-01-01"), pd.Timestamp("2024-12-31"))
        axes[0, col].set_title(f"{s.upper()} {a}")
        axes[1, col].axhline(0.9, color="k", lw=0.6)
    axes[0, 0].set_ylabel("adaptive level α_t")
    axes[1, 0].set_ylabel("rolling final coverage")
    axes[0, 0].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(run / "figures" / "covid_paths.png", dpi=200)
    plt.close(fig)

    if has_base:
        md.append("\n## All methods incl. baselines (primary setting, α* = 0.10; descriptive, not pre-registered tests)\n")
        meths = [m for m in ["ra_aci", "aci_mature", "aci_first", "oracle"] + BASE if m in set(P.method)]
        cv = P[P.method.isin(meths)].pivot(index="method", columns="series", values="final_coverage") if us else None
        if us:
            md.append("Final-vintage coverage by series:\n")
            cv = cv.loc[meths]
            cv.index = [LABEL[m] for m in meths]
            md.append(cv.round(3).to_markdown())
            md.append("\nInterval score relative to RA-ACI (mean IS ratio, >1 means RA-ACI is sharper/better):\n")
            isr = P[P.method.isin(meths)].pivot(index="method", columns="series", values="mean_interval_score")
            isr = (isr / isr.loc["ra_aci"]).loc[meths]
            isr.index = [LABEL[m] for m in meths]
            md.append(isr.round(3).to_markdown())
            md.append("")
        rows = []
        for m in meths:
            g = P[P.method == m]
            if us:
                gh = PH[PH.method == m].set_index("unit")
                rah = PH[PH.method == "ra_aci"].set_index("unit")
                d_ep = (gh.ep_excess_miscov - rah.ep_excess_miscov).dropna()
                rows.append(dict(method=LABEL[m], mean_final_cov=g.final_coverage.mean(),
                                 worst_final_cov=g.final_coverage.min(), whole_line=g.whole_line_share.mean(),
                                 empty=g.empty_share.mean(), ep_excess_mean=gh.ep_excess_miscov.mean(),
                                 RA_lower_ep=f"{int((d_ep > 0).sum())}/{int((d_ep != 0).sum())}",
                                 recovery_mean=gh.ep_recovery.mean()))
                continue
            ra = P[P.method == "ra_aci"].set_index("unit")
            gg = g.set_index("unit")
            d_ep = (gg.ep_excess_miscov - ra.ep_excess_miscov).dropna()
            rows.append(dict(method=LABEL[m], final_cov_gdp=g[g.series == "gdp"].final_coverage.mean(),
                             final_cov_ip=g[g.series == "ip"].final_coverage.mean(),
                             whole_line=g.whole_line_share.mean(), empty=g.empty_share.mean(),
                             ep_excess_2020=g.ep_excess_miscov.mean(),
                             RA_lower_2020=f"{int((d_ep > 0).sum())}/{int((d_ep != 0).sum())}",
                             IS_gdp=g[g.series == "gdp"].mean_interval_score.mean(),
                             IS_ip=g[g.series == "ip"].mean_interval_score.mean(),
                             recovery_gdp=g[g.series == "gdp"].ep_recovery.mean(),
                             recovery_ip=g[g.series == "ip"].ep_recovery.mean()))
        md.append(pd.DataFrame(rows).round(3).to_markdown(index=False))
        md.append("\n`RA_lower_2020`: units where RA-ACI's post-2020 excess miscoverage is lower than the method's (ties excluded).\n")
        md.append("\n### Interval score: method − RA-ACI per series (DM with HAC, Holm across series; positive favours RA-ACI)\n")
        rows = []
        for m in BASE:
            zs, ps, ds = [], [], []
            for (sr, ar), g in TG.query("step == 'const_0.02' and alpha == 0.1 and eval").groupby(["series", "area"]):
                piv = g.pivot(index="target", columns="method", values="interval_score")
                d = (piv[m] - piv.ra_aci).dropna()
                z, _, _ = nw_dm(d)
                zs.append(z); ps.append(2 * norm_sf(abs(z))); ds.append(d.mean())
            ph = holm(np.array(ps))
            zs = np.array(zs)
            rows.append(dict(method=LABEL[m], RA_lower_mean=f"{int((np.array(ds) > 0).sum())}/{len(ds)}",
                             RA_sig_better=int(((ph < 0.05) & (zs > 0)).sum()),
                             RA_sig_worse=int(((ph < 0.05) & (zs < 0)).sum()),
                             median_diff=float(np.median(ds))))
        md.append(pd.DataFrame(rows).round(3).to_markdown(index=False))
    (run / "results.md").write_text("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main(sys.argv[1])
