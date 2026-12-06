"""Protocol v3 Study B analysis: H6 (Spearman rho between s and D1/D2, permutation p within region x seed),
coverage vs s against the Theorem 3 bound, and the dose-response figure.
Usage: ~/.venvs/raoc/bin/python scripts/analyze_dose_response.py artifacts/runs/dose_v3_YYYYMMDD
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import rankdata  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
PERMS = 10000
SEED = 20261204


def spearman_perm(s, d, groups, perms=PERMS, seed=SEED):
    """One-sided (rho > 0) permutation test; s is shuffled within groups."""
    ok = np.isfinite(d)
    s, d, groups = s[ok], d[ok], groups[ok]
    rd = rankdata(d)
    rd = (rd - rd.mean()) / rd.std()

    def rho(x):
        rx = rankdata(x)
        rx = (rx - rx.mean()) / rx.std()
        return float(np.mean(rx * rd))

    obs = rho(s)
    rng = np.random.default_rng(seed)
    base = np.lexsort((np.arange(s.size), groups))       # positions grouped, original order within group
    cnt = 0
    for _ in range(perms):
        shuf = np.lexsort((rng.random(s.size), groups))   # same groups, random order within group
        x = np.empty_like(s)
        x[base] = s[shuf]
        cnt += rho(x) >= obs
    return obs, (cnt + 1) / (perms + 1), int(ok.sum())


def main(rd):
    run = ROOT / rd
    C = pd.read_csv(run / "cells.csv.gz")
    key = ["region", "seed", "s"]
    P = C.pivot_table(index=key, columns="method", values=["absdev", "episode_excess", "cov", "IS"])
    out = ["# Protocol v3 Study B results: semi-synthetic dose-response on FluView\n",
           f"Cells: {len(P)} (regions {C.region.nunique()} x seeds {C.seed.nunique()} x s {C.s.nunique()}).\n"]
    D = pd.DataFrame(index=P.index)
    D["D1_qt"] = P["absdev"]["qt_first_asym"] - P["absdev"]["ra_qt_asym"]
    D["D2_qt"] = P["episode_excess"]["qt_mature_asym"] - P["episode_excess"]["ra_qt_asym"]
    D["D1_aci"] = P["absdev"]["aci_first"] - P["absdev"]["ra_aci"]
    D["D2_aci"] = P["episode_excess"]["aci_mature"] - P["episode_excess"]["ra_aci"]
    D = D.reset_index()
    grp = (D.region + "_" + D.seed.astype(str)).values
    rows = []
    for col, role in [("D1_qt", "PRIMARY (H6)"), ("D2_qt", "secondary"), ("D1_aci", "secondary"), ("D2_aci", "secondary")]:
        rho, p, n = spearman_perm(D.s.values.astype(float), D[col].values.astype(float), grp)
        rows.append(dict(measure=col, role=role, spearman_rho=rho, perm_p_one_sided=p, n=n,
                         verdict=("SUPPORTED" if p < 0.05 else "NOT SUPPORTED") if role.startswith("PRIMARY") else "-"))
    out += ["## H6: does the RA advantage grow with revision size s?\n",
            "D1 = |cov_first - 0.90| - |cov_RA - 0.90| (validity gain over first release); "
            "D2 = delayed - RA episode excess (recovery gain). Permutation shuffles s within region x seed "
            f"({PERMS} permutations, seed {SEED}).\n", pd.DataFrame(rows).round(4).to_markdown(index=False)]

    # coverage / deviation by s
    def ci(x):
        x = x.dropna()
        return f"{x.mean():.3f} ± {1.96 * x.std(ddof=1) / np.sqrt(len(x)):.3f}" if len(x) > 1 else f"{x.mean():.3f}"

    rows = []
    for s, g in C.groupby("s"):
        r = dict(s=s)
        for m in ["qt_first_asym", "qt_mature_asym", "ra_qt_asym", "qt_oracle_asym", "aci_first", "aci_mature", "ra_aci",
                  "kuang_ot"]:
            r[m] = ci(g[g.method == m]["cov"])
        rows.append(r)
    out += ["\n## Final-vintage coverage by s (mean ± 95% CI over region x seed)\n", pd.DataFrame(rows).to_markdown(index=False)]
    rows = []
    for s, g in C.groupby("s"):
        rq = g[g.method == "ra_qt_asym"]
        rows.append(dict(s=s, ra_qt_absdev_max=rq.absdev.max(), thm3_bound_total_min=rq.thm3_bound_total.min(),
                         within_bound_share=(rq.absdev <= rq.thm3_bound_total + 1e-12).mean(),
                         D1_qt_mean=D[D.s == s].D1_qt.mean(), D2_qt_mean=D[D.s == s].D2_qt.mean(),
                         IS_ra_over_first=(P["IS"]["ra_qt_asym"] / P["IS"]["qt_first_asym"]).xs(s, level="s").median(),
                         IS_ra_over_delayed=(P["IS"]["ra_qt_asym"] / P["IS"]["qt_mature_asym"]).xs(s, level="s").median()))
    out += ["\n## Theorem 3 check and gains by s\n", pd.DataFrame(rows).round(4).to_markdown(index=False)]

    # figure
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for m, lab in [("qt_first_asym", "first-release QT"), ("qt_mature_asym", "delayed QT"), ("ra_qt_asym", "RA-QT"),
                   ("qt_oracle_asym", "oracle QT")]:
        g = C[C.method == m].groupby("s")
        mu, se = g.absdev.mean(), g.absdev.std() / np.sqrt(g.size())
        ax[0].errorbar(mu.index, mu.values, yerr=1.96 * se.values, marker="o", capsize=3, label=lab)
        mu2, se2 = g.episode_excess.mean(), g.episode_excess.std() / np.sqrt(g.size())
        ax[1].errorbar(mu2.index, mu2.values, yerr=1.96 * se2.values, marker="o", capsize=3, label=lab)
    ax[0].set(xlabel="revision scale s", ylabel="|final coverage − 0.90|", title="Validity vs revision size")
    ax[1].set(xlabel="revision scale s", ylabel="episode excess miscoverage", title="Stress episodes vs revision size")
    ax[0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(run / "fig_dose_response.png", dpi=150)
    tm = pd.read_csv(run / "timing.csv")
    out += ["\n## Runtime (seconds per call)\n", tm.groupby("method").sec.describe()[["count", "mean", "max"]].round(3).to_markdown()]
    (run / "results.md").write_text("\n".join(out))
    print("\n".join(out))


if __name__ == "__main__":
    main(sys.argv[1])
