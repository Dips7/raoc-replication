"""Paper figure for protocol v3 Study B (presentation only; reads the frozen run's cells.csv.gz, computes nothing new).
Usage: ~/.venvs/raoc/bin/python -I scripts/plot_dose_response_paper.py artifacts/runs/dose_v3_20261204
Writes artifacts/figures/fig_dose_response.{pdf,png}.
Colours: validated categorical slots 1-4 (dataviz reference palette, CVD-safe); every series also has its own
marker and line style because slots 2-4 are below 3:1 contrast on white.
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
SERIES = [  # method, label, colour, marker, linestyle
    ("ra_qt_asym", "RA-QT (retroactive)", "#257de0", "o", "-"),
    ("qt_first_asym", "first-release QT", "#f47230", "s", "--"),
    ("qt_mature_asym", "delayed QT (mature only)", "#00b894", "^", "-."),
    ("qt_oracle_asym", "oracle QT (infeasible)", "#f2a600", "D", ":"),
]
TEXT, GRID = "#333333", "#e3e3e3"


def style(ax):
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color("#999999")
    ax.tick_params(colors=TEXT, labelsize=8)
    ax.set_xticks([0, 0.1, 0.2, 0.35, 0.5])


def main(rd):
    run = ROOT / rd
    C = pd.read_csv(run / "cells.csv.gz")
    plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "text.color": TEXT,
                         "axes.labelcolor": TEXT})
    fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.4))
    for m, lab, col, mk, ls in SERIES:
        g = C[C.method == m].groupby("s")
        n = g.size()
        for k, (val, a) in enumerate([("cov", ax[0]), ("cov", ax[1]), ("episode_excess", ax[2])]):
            if k == 1 and m == "qt_first_asym":
                continue
            mu, se = g[val].mean(), g[val].std() / np.sqrt(n)
            a.errorbar(mu.index, mu.values, yerr=1.96 * se.values, color=col, marker=mk, ms=5, ls=ls, lw=1.6,
                       capsize=2, label=lab if k == 0 else None, mec="white", mew=0.8)
    for a in ax[:2]:
        a.axhline(0.90, color="#666666", lw=0.8, ls=(0, (4, 3)))
    ax[0].set(xlabel="revision scale s", ylabel="final-vintage coverage", title="(a) coverage of the final value")
    ax[0].set_ylim(0.55, 0.95)
    ax[1].set(xlabel="revision scale s", title="(b) panel (a) zoomed, first-release omitted")
    ax[1].set_ylim(0.884, 0.904)
    ax[2].set(xlabel="revision scale s", ylabel="excess miscoverage in stress episodes",
              title="(c) stress episodes (lower is better)")
    for a in ax:
        style(a)
    ax[0].text(0.5, 0.902, "nominal 0.90", ha="right", va="bottom", fontsize=7, color="#666666")
    fig.legend(loc="upper center", ncol=4, frameon=False, fontsize=8, bbox_to_anchor=(0.5, 1.02))
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    out = ROOT / "artifacts" / "figures"
    out.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(out / f"fig_dose_response.{ext}", dpi=200)
    print(f"wrote {out}/fig_dose_response.pdf/.png")


if __name__ == "__main__":
    main(sys.argv[1])
