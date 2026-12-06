"""Summarise the value-blind availability audit (protocol v3, Phase 0). Reads availability.csv.gz only."""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
A = pd.read_csv(ROOT / "data/raw/covidcast_audit/availability.csv.gz")
A["date"] = pd.to_datetime(A.day.astype(str))
A["issue_date"] = pd.to_datetime(A.issue.astype(str))
bad = ((A.issue_date - A.date).dt.days != A.lag).sum()
print(f"records {len(A):,}; issue-day != lag mismatches: {bad}")
days = pd.date_range("2020-02-01", "2026-09-17")
nstates = A.geo.nunique()
print(f"states {nstates}")

# share of state-days present, by lag and year (denominator: days whose issue date <= 2026-09-21)
A["year"] = A.date.dt.year
rows = []
for L, g in A.groupby("lag"):
    for y in range(2020, 2027):
        dd = days[(days.year == y) & (days + pd.Timedelta(days=L) <= pd.Timestamp("2026-09-21"))]
        if len(dd) == 0:
            continue
        rows.append(dict(lag=L, year=y, share=len(g[g.year == y]) / (len(dd) * nstates)))
S = pd.DataFrame(rows).pivot(index="lag", columns="year", values="share")
print("\nShare of state-days with a record at exactly this lag:\n", S.round(2).to_string())

# smallest lag present per (state, day): the effective first release
first = A.groupby(["geo", "date"]).lag.min()
fl = first.groupby(first.index.get_level_values("date").to_period("Q")).describe()[["count", "min", "50%", "max"]]
print("\nEffective first-release lag (min lag per state-day), by quarter:\n", fl.to_string())

# per-day share of states with each candidate L1 and with lag 56
cnt = A.groupby(["date", "lag"]).geo.nunique().unstack(fill_value=0) / nstates
for L1 in (1, 2, 3, 4, 5):
    if L1 in cnt and 56 in cnt:
        ok = (cnt[L1] >= 0.9) & (cnt[56] >= 0.9)
        print(f"L1={L1}: days with >=90% states at L1 and 56: {int(ok.sum())}; first {ok[ok].index.min()}, last {ok[ok].index.max()}")
