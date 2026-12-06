"""Kuang (2026, arXiv:2607.05882v2) SPF replication check, protocol v1 section 5 and Deviation 5.

Targets (Table 2 Panel A, nominal 90%, 30 origins 2018Q3-2025Q4, equal-weighted over 20 cells):
    DA 0.800, DS 0.790, RA 0.809, BM 0.859, OT 0.839.
Run once: ~/.venvs/raoc/bin/python -I -W ignore scripts/replicate_kuang_spf.py artifacts/runs/kuang_spf_YYYYMMDD
"""
from __future__ import annotations

import hashlib
import re
import json
import sys
from datetime import date, timedelta
from pathlib import Path

import numpy as np
import openpyxl.reader.excel as _rx
import pandas as pd

_rx.ExcelReader.read_properties = lambda self: None     # employMvMd.xlsx has malformed document metadata

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from raoc.baselines import _q_lower, _q_upper, _signed_interval, ot_strip  # noqa: E402
from raoc.events import conformal_radius  # noqa: E402

D = ROOT / "data" / "raw" / "philfed"
A = 0.10
PAPER = {"DA": 0.800, "DS": 0.790, "RA": 0.809, "BM": 0.859, "OT": 0.839}
EVAL = [(y, q) for y in range(2018, 2026) for q in range(1, 5) if (y, q) >= (2018, 3)]      # 30 origins
FIRST_SURVEY = (1996, 1)
VARS = ["CPI", "EMP", "INDPROD", "PCE", "RGDP"]


def qidx(y, q):
    return y * 4 + (q - 1)


def survey_date(y, q):
    return date(y, 3 * q - 1, 10)


# ------------------------------------------------------------------ SPF forecasts
def spf(var, kind):
    """DataFrame indexed by survey qidx with columns h0, h1 (forecast of quarter Q+h)."""
    if var in ("RGDP", "INDPROD"):
        df = pd.read_excel(D / f"{kind}Growth.xlsx", sheet_name=var)
        c = "drgdp" if var == "RGDP" else "dindprod"
        out = pd.DataFrame({"h0": df[f"{c}2"], "h1": df[f"{c}3"]})
    elif var in ("CPI", "PCE"):
        df = pd.read_excel(D / f"{kind}Level.xlsx", sheet_name=var)
        out = pd.DataFrame({"h0": df[f"{var}2"], "h1": df[f"{var}3"]})
    else:
        df = pd.read_excel(D / f"{kind}Level.xlsx", sheet_name="EMP")
        out = pd.DataFrame({"h0": df["EMP2"] - df["EMP1"], "h1": df["EMP3"] - df["EMP2"]})
    out.index = [qidx(int(y), int(q)) for y, q in zip(df.YEAR, df.QUARTER)]
    return out.apply(pd.to_numeric, errors="coerce")


# ------------------------------------------------------------------ RTDSM outcomes
FILES = {"RGDP": ("routputMvQd.xlsx", "M", "Q"), "EMP": ("employMvMd.xlsx", "M", "M"),
         "INDPROD": ("iptMvMd.xlsx", "M", "M"), "CPI": ("cpiQvMd.xlsx", "Q", "M"), "PCE": ("pconQvQd.xlsx", "Q", "Q")}


def vintage_date(col, vfreq):
    """RTDSM column name -> vintage date: 'EMPLOY65M1' -> 1965-01-15; 'CPI26Q4' -> 2026-11-15."""
    if vfreq == "M":
        yy, m = map(int, re.search(r"(\d\d)M(\d{1,2})$", col).groups())
    else:
        yy, qq = map(int, re.search(r"(\d\d)Q(\d)$", col).groups())
        m = 3 * qq - 1
    return date(1900 + yy if yy >= 60 else 2000 + yy, m, 15)


def outcomes(var):
    """For each target quarter (qidx): first-release value v, its date D1, and the 180-day value w."""
    f, vfreq, dfreq = FILES[var]
    df = pd.read_excel(D / f)
    obs = df.iloc[:, 0].astype(str)
    X = df.iloc[:, 1:].apply(pd.to_numeric, errors="coerce")
    vdates = [vintage_date(c, vfreq) for c in X.columns]
    if dfreq == "M":
        yq = [(int(s[:4]), (int(s[5:7]) - 1) // 3 + 1) for s in obs]
        X["_q"] = [qidx(y, q) for y, q in yq]
        cnt = X.groupby("_q").count()
        Q = X.groupby("_q").mean().where(cnt == 3)                  # quarterly average needs all 3 months
    else:
        Q = X.copy()
        Q.index = [qidx(int(s[:4]), int(s[-1])) for s in obs]
    Q = Q.sort_index()
    if var == "EMP":
        G = Q - Q.shift(1)
    else:
        G = 100 * ((Q / Q.shift(1)) ** 4 - 1)
    G = G.where(pd.Series(G.index, index=G.index).diff().eq(1), axis=0)   # needs the previous quarter
    rows = {}
    vd = np.array(vdates)
    for t in G.index:
        vals = G.loc[t].values
        ok = np.flatnonzero(np.isfinite(vals))
        if ok.size == 0:
            continue
        k1 = ok[0]
        d1 = vd[k1]
        later = ok[vd[ok] <= d1 + timedelta(days=180)]
        kw = later[-1]
        rows[t] = dict(v=vals[k1], d1=d1, w=vals[kw], dw=vd[kw], complete=d1 + timedelta(days=180) <= vd.max())
    return pd.DataFrame.from_dict(rows, orient="index")


# Kuang (2026 v2) quantile conventions (Deviation 6)
def q_minus(x, p):
    """max{z: F(z-) <= p}: the largest sample point with at most n*p points strictly below it."""
    s = np.sort(x)
    below = np.searchsorted(s, s, side="left") / s.size
    return float(s[below <= p + 1e-12].max())


def q_plus(x, p):
    """min{z: F(z) >= p}."""
    s = np.sort(x)
    cdf = np.searchsorted(s, s, side="right") / s.size
    return float(s[cdf >= p - 1e-12].min())


CONV = "ours"


# ------------------------------------------------------------------ intervals at one origin
def interval(method, e_late, e_latest, e_early, rev):
    if method == "DA":
        if e_late.size < 20:
            return None
        q = conformal_radius(np.abs(e_late), A)
        return -q, q
    if method == "DS":
        if e_late.size < 20:
            return None
        return _signed_interval(e_late, A) if CONV == "ours" else (q_minus(e_late, A / 2), q_plus(e_late, 1 - A / 2))
    if method == "RA":
        if e_latest.size < 20:
            return None
        q = conformal_radius(np.abs(e_latest), A)
        return -q, q
    if method == "BM":
        e, d = e_early[-40:], rev[-40:]
        if e.size < 20 or d.size < 12:
            return None
        if CONV == "ours":
            return _q_lower(e, A / 4) + _q_lower(d, A / 4), _q_upper(e, 1 - A / 4) + _q_upper(d, 1 - A / 4)
        return q_minus(e, A / 4) + q_minus(d, A / 4), q_plus(e, 1 - A / 4) + q_plus(d, 1 - A / 4)
    if method == "OT":
        e, d = e_early[-12:], rev[-12:]
        if e.size < 12 or d.size < 12:
            return None
        return ot_strip(e, d, A, m=12, n_left=200) if CONV == "ours" else ot_exhaustive(e, d)
    raise ValueError(method)


def ot_exhaustive(e, d):
    """Shortest [l, u] over all pairwise-sum endpoints with worst-case coupling mass >= 1 - A."""
    from raoc.baselines import worst_mass
    sums = np.unique(e[:, None] + d[None, :])
    best = None
    for i, l in enumerate(sums):
        cand = sums[i:]
        if worst_mass(e, d, l, cand[-1]) < 1 - A - 1e-12:
            break
        lo_i, hi_i = 0, cand.size - 1
        while lo_i < hi_i:
            mid = (lo_i + hi_i) // 2
            if worst_mass(e, d, l, cand[mid]) >= 1 - A - 1e-12:
                hi_i = mid
            else:
                lo_i = mid + 1
        u = cand[hi_i]
        if best is None or (u - l, l, u) < (best[1] - best[0], best[0], best[1]):
            best = (l, u)
    return best if best is not None else (-np.inf, np.inf)


def run_cell(var, kind, h, Y):
    F = spf(var, kind)[f"h{h}"]
    hist_targets = []      # (target qidx, forecast)
    for sq in sorted(F.index):
        if sq < qidx(*FIRST_SURVEY):
            continue
        t = sq + h
        if np.isfinite(F.loc[sq]) and t in Y.index:
            hist_targets.append((t, float(F.loc[sq])))
    rows = []
    for (y, q) in EVAL:
        sq = qidx(y, q)
        s = survey_date(y, q)
        t = sq + h
        if sq not in F.index or not np.isfinite(F.loc[sq]) or t not in Y.index or not Y.loc[t].complete:
            continue
        f = float(F.loc[sq])
        target = Y.loc[t]
        past = [(u, fu) for (u, fu) in hist_targets if u < t]   # forecast made at survey u - h <= sq - 1
        e_late, e_latest, e_early, rev = [], [], [], []
        for u, fu in past:
            r = Y.loc[u]
            if r.d1 > s:
                continue
            e_early.append(r.v - fu)
            w_released = r.d1 + timedelta(days=180) <= s
            if w_released:
                e_late.append(r.w - fu)
                rev.append(r.w - r.v)
                e_latest.append(r.w - fu)
            else:
                e_latest.append(r.v - fu)
        arr = lambda x: np.asarray(x, float)  # noqa: E731
        for m in PAPER:
            iv = interval(m, arr(e_late), arr(e_latest), arr(e_early), arr(rev))
            if iv is None:
                continue
            lo, hi = f + iv[0], f + iv[1]
            rows.append(dict(var=var, kind=kind, h=h, origin=f"{y}Q{q}", method=m, f=f, y=target.w,
                             lo=lo, hi=hi, covered=bool(lo <= target.w <= hi), width=hi - lo,
                             n_late=len(e_late), n_early=len(e_early), n_rev=len(rev)))
    return rows


def main(rd, conv="ours"):
    global CONV
    CONV = conv
    out = ROOT / rd
    if out.exists():
        sys.exit(f"refusing to overwrite {out}")
    out.mkdir(parents=True)
    rows, meta = [], {}
    for var in VARS:
        Y = outcomes(var)
        meta[var] = dict(targets=len(Y), mean_abs_rev=float((Y.w - Y.v).abs().mean()))
        for kind in ("median", "mean"):
            for h in (0, 1):
                rows += run_cell(var, kind, h, Y)
    R = pd.DataFrame(rows)
    R.to_csv(out / "intervals.csv", index=False)
    cell = R.groupby(["method", "var", "kind", "h"]).agg(cov=("covered", "mean"), n=("covered", "size"),
                                                         width=("width", "median")).reset_index()
    cell.to_csv(out / "cells.csv", index=False)
    summ = cell.groupby("method").agg(coverage=("cov", "mean"), cells=("cov", "size"), N=("n", "sum")).reindex(list(PAPER))
    summ["paper"] = pd.Series(PAPER)
    summ["diff"] = summ.coverage - summ.paper
    summ["within_0.02"] = summ["diff"].abs() <= 0.02
    lines = [f"# Kuang (2026, v2) SPF replication check (protocol v1 section 5; quantile conventions: {CONV})\n",
             f"Origins {EVAL[0]}..{EVAL[-1]} ({len(EVAL)}); nominal 90%; coverage averaged within cells, then equally across cells.\n",
             summ.round(3).to_markdown(), "\n## Per cell\n",
             cell.pivot_table(index=["var", "kind", "h"], columns="method", values="cov").round(3).to_markdown(),
             "\n## Observations per cell\n", cell.pivot_table(index=["var", "kind", "h"], columns="method", values="n").to_markdown(),
             "\n## Outcome construction\n", pd.DataFrame(meta).T.round(3).to_markdown()]
    (out / "results.md").write_text("\n".join(lines))
    man = {"protocol_sha256": hashlib.sha256((ROOT / "docs/protocol.md").read_bytes()).hexdigest(),
           "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
           "raw": json.loads((D / "manifest.json").read_text())["files"]}
    (out / "manifest.json").write_text(json.dumps(man, indent=2, default=str))
    print("\n".join(lines))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "ours")
