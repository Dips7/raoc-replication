"""H4 tables for a WEO run (protocol Amendment 2). Descriptive; writes results.md in the run dir.
Usage: ~/.venvs/raoc/bin/python scripts/analyze_weo.py artifacts/runs/weo_YYYYMMDD
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("an", ROOT / "scripts/analyze_oecd.py")
AN = importlib.util.module_from_spec(spec)
spec.loader.exec_module(AN)
LABEL = AN.LABEL
ORDER = ["ra_aci", "aci_mature", "aci_first", "oracle"] + AN.BASE


def main(rd):
    run = ROOT / rd
    R = pd.read_csv(run / "runs.csv")
    C = pd.read_csv(run / "countries.csv")
    TG = pd.read_csv(run / "targets.csv.gz")
    prim = lambda d: d[(d.span == "primary") & (d.alpha == 0.1) & d.step.isin(["const_0.02", "-"])]
    P, PC = prim(R), prim(C)
    md = [f"# Tier 2 (IMF WEO, pooled panel) results ({run.name})\n",
          "Amendment 2: 15 economies pooled per variable; annual clock; forecast = WEO projection from the "
          "October t−1 edition; mature = October t+2 edition; window 5 years (75 scores); evaluation 2014–2022 "
          "(≤135 targets per variable). Primary: γ = 0.02, α* = 0.10. **H4 is descriptive.**\n"]
    for var in ["gdp", "cpi"]:
        p = P[P.variable == var].set_index("method").loc[ORDER]
        t = p[["n_eval", "final_coverage", "first_coverage", "net_crossing", "median_width", "whole_line_share",
               "mean_interval_score", "ep_excess_miscov"]].copy()
        pc = PC[PC.variable == var].pivot(index="country", columns="method", values="final_coverage")
        t["worst_country_cov"] = pc.min()
        t["mean_abs_country_dev"] = (pc - 0.9).abs().mean()
        ep = PC[PC.variable == var].pivot(index="country", columns="method", values="ep_excess_miscov")
        t["RA_lower_2020_21"] = [f"{int(((ep[m] - ep.ra_aci) > 0).sum())}/{int(((ep[m] - ep.ra_aci) != 0).sum())}"
                                 if m != "ra_aci" else "—" for m in ORDER]
        t.index = [LABEL[m] for m in ORDER]
        md += [f"\n## {var.upper()}: all methods (pooled over 15 economies)\n", t.round(3).to_markdown()]
        # DM on pooled interval score, targets in issue order
        g = TG[(TG.variable == var) & TG["eval"] & (TG.alpha == 0.1) & TG.step.isin(["const_0.02", "-"])]
        g = g.assign(key=g.year.astype(str) + "_" + g.country)
        piv = g.pivot(index="key", columns="method", values="interval_score")
        rows = []
        for m in ORDER[1:]:
            d = (piv[m] - piv.ra_aci).dropna()
            z, n, L = AN.nw_dm(d.values)
            rows.append(dict(method=LABEL[m], mean_diff=d.mean(), dm_z=z, p_two_sided=2 * AN.norm_sf(abs(z)), n=n))
        md += ["\nInterval score, method − RA-ACI (positive favours RA-ACI; DM with Newey–West, pooled stream, "
               "not adjusted):\n", pd.DataFrame(rows).round(3).to_markdown(index=False)]
        md += ["\nPer-country final coverage:\n",
               pc[ORDER].rename(columns=LABEL).round(3).to_markdown()]
        # sign test RA vs delayed on 2020–21 per country
        d = (ep.aci_mature - ep.ra_aci)
        pos, n = int((d > 0).sum()), int((d != 0).sum())
        md.append(f"\n2020–21 episode, delayed − RA-ACI excess miscoverage per country: RA lower in {pos} of {n} "
                  f"non-tied countries (one-sided sign test p = {AN.binom_sf(pos, n) if n else float('nan'):.3f}); "
                  f"each country contributes only 2 targets, so most units tie.\n")
    md.append("\n## Sensitivity (pooled final coverage and 2020–21 excess; RA-ACI / delayed / first)\n")
    srows = []
    for (var, span, st, a), g in R[R.method.isin(["ra_aci", "aci_mature", "aci_first"])].groupby(
            ["variable", "span", "step", "alpha"]):
        g = g.set_index("method")
        srows.append(dict(variable=var, span=span, step=st, alpha=a,
                          cov=" / ".join(f"{g.loc[m, 'final_coverage']:.3f}" for m in ["ra_aci", "aci_mature", "aci_first"]),
                          ep_excess=" / ".join(f"{g.loc[m, 'ep_excess_miscov']:.3f}" for m in ["ra_aci", "aci_mature", "aci_first"]),
                          IS=" / ".join(f"{g.loc[m, 'mean_interval_score']:.2f}" for m in ["ra_aci", "aci_mature", "aci_first"])))
    md.append(pd.DataFrame(srows).to_markdown(index=False))
    n = int(P[(P.method == "ra_aci")].n_eval.min())
    dK = 2 * 15 + 14   # largest delay in real targets between issue and mature feedback (slot encoding)
    md.append(f"\n## Theorem 1 bound\nWith N = {n} evaluated targets per variable, γ = 0.02 and a maximum feedback "
              f"delay of about {dK} targets, 1/(γN) + (2d_K+1)/N = {1 / (0.02 * n) + (2 * dK + 1) / n:.2f}: "
              "the deterministic bound is vacuous at this sample size, as H4 anticipates.\n")
    (run / "results.md").write_text("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main(sys.argv[1])
