"""Paper figure for protocol v3 Study A (presentation only; parses the frozen run's results.md).
Usage: ~/.venvs/raoc/bin/python -I scripts/plot_covidcast_paper.py artifacts/runs/covidcast_v3_20261204
Panel (b) is an exploratory, descriptive association (not a pre-registered test).
"""
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
BLUE, ORANGE, TEXT, GRID = "#257de0", "#f47230", "#333333", "#e3e3e3"


def table_after(md, heading):
    sec = md[md.index(heading):]
    lines = [ln for ln in sec.splitlines() if ln.startswith("|")]
    out, started = [], False
    for ln in sec.splitlines()[1:]:
        if ln.startswith("|"):
            out.append(ln)
            started = True
        elif started:
            break
    head = [c.strip() for c in out[0].strip("|").split("|")]
    rows = [[c.strip() for c in r.strip("|").split("|")] for r in out[2:]]
    return pd.DataFrame(rows, columns=head)


def main(rd):
    md = (ROOT / rd / "results.md").read_text()
    cov = table_after(md, "Per-state final coverage").set_index("state").astype(float)
    rev = table_after(md, "## Revision size").set_index("state")
    rev = rev[["median_abs"]].astype(float)
    df = cov.join(rev)
    df["D1"] = (df.qt_first_asym - 0.9).abs() - (df.ra_qt_asym - 0.9).abs()
    df = df.sort_values("qt_first_asym")
    rho, p = spearmanr(df.median_abs, df.D1)

    plt.rcParams.update({"font.size": 9, "text.color": TEXT, "axes.labelcolor": TEXT})
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 7.2), gridspec_kw={"width_ratios": [1.6, 1]})
    y = np.arange(len(df))
    a = ax[0]
    a.hlines(y, df.qt_first_asym, df.ra_qt_asym, color="#bbbbbb", lw=1)
    a.plot(df.qt_first_asym, y, "s", color=ORANGE, ms=4.5, mec="white", mew=0.6, label="first-release QT")
    a.plot(df.ra_qt_asym, y, "o", color=BLUE, ms=4.5, mec="white", mew=0.6, label="RA-QT")
    a.axvline(0.9, color="#666666", lw=0.8, ls=(0, (4, 3)))
    a.set_yticks(y)
    a.set_yticklabels(df.index.str.upper(), fontsize=6.5)
    a.set_ylim(-1, len(df))
    a.set(xlabel="final-vintage coverage (2020-10-31 to 2026-07-27)", title="(a) coverage by state, sorted by first-release QT")
    a.legend(frameon=False, fontsize=8, loc="upper left")
    b = ax[1]
    b.scatter(df.median_abs, df.D1, s=16, color=BLUE, edgecolor="white", lw=0.5)
    b.axhline(0, color="#666666", lw=0.8)
    b.set(xlabel="median relative |revision|, lag 56 vs lag 4 (fraction)", ylabel="validity gain $D_1$ of RA-QT",
          title=f"(b) gain vs revision size (exploratory)\nSpearman ρ = {rho:.2f}, p = {p:.3f}")
    for s in ("top", "right"):
        a.spines[s].set_visible(False)
        b.spines[s].set_visible(False)
    a.grid(axis="x", color=GRID, lw=0.6)
    b.grid(color=GRID, lw=0.6)
    fig.tight_layout()
    out = ROOT / "artifacts" / "figures"
    out.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(out / f"fig_covidcast_states.{ext}", dpi=200)
    print(f"rho={rho:.3f} p={p:.4f} n={len(df)}; states with D1>0: {(df.D1 > 0).sum()}")


if __name__ == "__main__":
    main(sys.argv[1])
