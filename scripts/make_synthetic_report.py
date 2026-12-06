"""Tables and figures for a synthetic run directory.

Usage: ~/.venvs/raoc/bin/python scripts/make_synthetic_report.py artifacts/runs/synthetic_20261204b
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from raoc.events import ReleaseSchedule, ar_forecaster, simulate  # noqa: E402
from raoc.synthetic import generate, panel_label_fn  # noqa: E402

ORDER = ["aci_first", "aci_mature", "ra_aci", "oracle"]
LABEL = {"aci_first": "ACI, first release", "aci_mature": "ACI, mature only (delayed)",
         "ra_aci": "RA-ACI (ours)", "oracle": "Oracle (infeasible)"}
COLOR = {"aci_first": "#b0b0b0", "aci_mature": "#d08c3c", "ra_aci": "#2f6db3", "oracle": "#333333"}


def mean_ci(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if x.size == 0:
        return "–"
    se = x.std(ddof=1) / np.sqrt(x.size) if x.size > 1 else 0.0
    return f"{x.mean():.3f} ± {1.96 * se:.3f}"


def table(df, rows, col, methods=ORDER):
    t = df.groupby(rows + ["method"])[col].apply(mean_ci).unstack("method")[methods]
    t.columns = [LABEL[m] for m in methods]
    return t


def main(run_dir):
    run = ROOT / run_dir
    df = pd.read_csv(run / "runs.csv")
    figs = run / "figures"
    figs.mkdir(exist_ok=True)
    md = []
    ra = df[df.method == "ra_aci"]
    viol = int((ra.theorem_gap_all > ra.theorem_bound + 1e-12).sum())
    md.append(f"# Synthetic study tables ({run.name})\n")
    md.append(f"Runs: {len(df)} rows. RA-ACI Theorem 1 violations: **{viol} of {len(ra)}**. "
              f"Max gap/bound ratio: {(ra.theorem_gap_all / ra.theorem_bound).max():.3f}.\n")
    g = df[df.gamma == 0.05]
    nonadv = g[g.scenario != "adversarial"]
    sections = [
        ("Final-vintage coverage (nominal 0.90), γ=0.05", nonadv, ["scenario", "revision"], "final_coverage"),
        ("First-release coverage, γ=0.05", nonadv, ["scenario", "revision"], "first_coverage"),
        ("Final coverage by d_K, γ=0.05 (non-adversarial)", nonadv, ["dK"], "final_coverage"),
        ("Post-shift excess miscoverage (20 periods after shift), γ=0.05", g[g.scenario == "level_shift"], ["dK"], "post_shift_excess_miscoverage"),
        ("Final coverage in stress periods, γ=0.05", g[g.scenario == "stress"], ["revision"], "final_coverage_stress"),
        ("Final coverage in calm periods, γ=0.05", g[g.scenario == "stress"], ["revision"], "final_coverage_calm"),
        ("Median interval score vs mature value, γ=0.05", nonadv, ["scenario", "revision"], "median_interval_score"),
        ("Share of whole-line intervals, γ=0.05", nonadv, ["dK"], "frac_whole_line"),
        ("Mean |feedback deficit| of RA-ACI signal, γ=0.05", nonadv, ["dK"], "mean_abs_deficit_ra"),
        ("Mean |feedback deficit| of mature-only signal, γ=0.05", nonadv, ["dK"], "mean_abs_deficit_mature"),
        ("Final coverage, γ=0.01", df[(df.gamma == 0.01) & (df.scenario != "adversarial")], ["scenario"], "final_coverage"),
        ("Adversarial: final coverage", df[df.scenario == "adversarial"], ["gamma"], "final_coverage"),
    ]
    for title, d, rows, col in sections:
        md.append(f"\n## {title}\n")
        md.append(table(d, rows, col).to_markdown())
        md.append("")
    (run / "tables.md").write_text("\n".join(md))

    # Fig 1: theorem check
    fig, ax = plt.subplots(figsize=(4.6, 4))
    for gm, mk in [(0.01, "o"), (0.05, "s")]:
        r = ra[ra.gamma == gm]
        ax.scatter(r.theorem_bound, r.theorem_gap_all, s=8, alpha=0.4, marker=mk, label=f"γ={gm}")
    lim = ra.theorem_bound.max() * 1.05
    ax.plot([0, lim], [0, lim], "k--", lw=1, label="gap = bound")
    ax.set_xlabel("Theorem 1 bound")
    ax.set_ylabel("|final miscoverage − α*|")
    ax.set_title("RA-ACI: observed gap vs Theorem 1 bound")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(figs / "fig1_theorem_check.png", dpi=200)
    plt.close(fig)

    # Fig 2: post-shift excess miscoverage vs dK
    ls = g[g.scenario == "level_shift"]
    fig, ax = plt.subplots(figsize=(5, 3.6))
    for m in ORDER:
        s = ls[ls.method == m].groupby("dK").post_shift_excess_miscoverage
        mu, se = s.mean(), s.std() / np.sqrt(s.count())
        ax.errorbar(mu.index, mu.values, yerr=1.96 * se.values, marker="o", capsize=3,
                    color=COLOR[m], label=LABEL[m])
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xlabel("Release lag of mature vintage d_K")
    ax.set_ylabel("Excess final miscoverage\n(20 periods after shift)")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(figs / "fig2_post_shift_excess.png", dpi=200)
    plt.close(fig)

    # Fig 3: one level-shift path, K=3, dK=8
    sched = ReleaseSchedule.spread(3, 8)
    panel = generate(400, sched, "level_shift", "news", 7)
    fig, axes = plt.subplots(2, 1, figsize=(6.4, 5), sharex=True)
    tau = panel.shift_time
    for m in ORDER:
        r = simulate(m, sched, 400, panel_label_fn(panel), gamma=0.05,
                     forecaster=ar_forecaster(0.0, panel.params.phi))
        axes[0].plot(r.alpha[:400], color=COLOR[m], lw=1.2, label=LABEL[m])
        mk = pd.Series(r.miss[:, -1]).rolling(10).mean()
        axes[1].plot(1 - mk, color=COLOR[m], lw=1.2)
    for a in axes:
        a.axvline(tau, color="red", lw=0.8, ls=":")
        a.set_xlim(tau - 40, tau + 60)
    axes[0].set_ylabel("adaptive level α_t")
    axes[0].legend(frameon=False, fontsize=7, ncol=2)
    axes[1].axhline(0.9, color="k", lw=0.6)
    axes[1].set_ylabel("rolling final coverage (10)")
    axes[1].set_xlabel("issue time t (red: level shift)")
    fig.tight_layout()
    fig.savefig(figs / "fig3_shift_path_K3_dK8.png", dpi=200)
    plt.close(fig)

    # Fig 4: first vs final coverage, naive vs RA
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    cells = nonadv.groupby(["scenario", "revision"]).size().index.tolist()
    x = np.arange(len(cells))
    for i, m in enumerate(["aci_first", "ra_aci"]):
        sub = nonadv[nonadv.method == m].groupby(["scenario", "revision"])
        ax.bar(x + (i - 0.5) * 0.38, sub.final_coverage.mean().loc[cells].values, 0.38,
               color=COLOR[m], label=LABEL[m] + " (final)")
        ax.scatter(x + (i - 0.5) * 0.38, sub.first_coverage.mean().loc[cells].values,
                   color="k", marker="_", s=120, zorder=3)
    ax.axhline(0.9, color="k", lw=0.6, ls="--")
    ax.set_xticks(x, [f"{a}\n{b}" for a, b in cells], fontsize=7)
    ax.set_ylim(0.8, 0.97)
    ax.set_ylabel("coverage (bar: final; dash: first release)")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(figs / "fig4_first_vs_final.png", dpi=200)
    plt.close(fig)
    print((run / "tables.md").read_text())


if __name__ == "__main__":
    main(sys.argv[1])
