"""Protocol v3 Study A episode windows and the burn-in truncation rule."""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
_s = importlib.util.spec_from_file_location("ac", ROOT / "scripts/analyze_covidcast.py")
AC = importlib.util.module_from_spec(_s)
_s.loader.exec_module(AC)


def test_windows_map_to_days():
    days = np.array([20201031, 20201101, 20210115, 20210116, 20210701, 20220131, 20220201, 20260131, 20260201])
    ep = AC.episode_of(days)
    assert list(ep) == [None, "winter_2020", "winter_2020", None, "delta", "omicron_ba1", None, "winter_2025_26", None]


def test_eight_non_overlapping_episodes_inside_evaluation():
    assert len(AC.EPISODES) == 8
    spans = sorted(AC.EPISODES.values())
    assert all(a[1] < b[0] for a, b in zip(spans, spans[1:]))
    assert spans[0][0] >= 20201031            # first evaluation day (Amendment 0, item 3)
    assert spans[-1][1] <= 20260727


def test_unit_table_drops_burnin_days_and_short_units():
    days = pd.date_range("2020-10-20", "2020-11-10").strftime("%Y%m%d").astype(int).values
    n = days.size
    G = pd.DataFrame(dict(state="xx", method="m", day=days, t=np.arange(n),
                          eval=days >= 20201105, m_mature=np.zeros(n)))
    U = AC.unit_table(G, 0.1)
    assert len(U) == 1 and U.n.iloc[0] == (days >= 20201105).sum() and np.isclose(U.excess.iloc[0], -0.1)
    G["eval"] = days >= 20201108                # only 3 evaluation days in the episode -> dropped
    assert AC.unit_table(G, 0.1).empty
