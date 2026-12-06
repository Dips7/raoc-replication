# Phase 2 — Synthetic study results (4 December 2026)

**Run:** `artifacts/runs/synthetic_20261204b/` (`runs.csv`, `tables.md`, `figures/`, `manifest.json`).

## Design
- T = 400 targets, α* = 0.1, rolling calibration window 100, burn-in 50 excluded from coverage metrics (included in the Theorem 1 check, which covers all targets).
- Release schedules (K, d_K): (2,2), (2,4), (2,8), (3,4), (3,8), (5,8); d_1 = 1.
- Cells: {stable, stress, level shift} × {news, noise} revisions, plus a deterministic adversary (first release inside the interval, final vintage outside). 30 seeds per stochastic cell; γ ∈ {0.01, 0.05}.
- Revision size: sd(total revision) = 0.6 × innovation sd; stress multiplies both by 2.5. Level shift of 3σ at t = 200.
- Point forecaster: real-time AR(1) on the latest visible first release (true φ, mean 0; it is not told about the shift).
- Methods: ACI on first releases; delayed ACI on mature labels only; **RA-ACI**; infeasible oracle (mature value known at first-release time).
- 108 unit tests pass: exact telescoping, K = 1 equivalence of the three feasible methods, Lemma 2 range, Theorem 1 at **every** horizon, Proposition 2 identity, no-lookahead (perturbing future labels leaves earlier intervals unchanged), and the news/noise structure.

## Findings (γ = 0.05 unless stated; mean ± 95% CI across seeds)

1. **Theorem 1 holds in all 2,172 RA-ACI runs**, including the adversary; the largest observed gap is 22% of the bound, so the bound is valid but loose (Fig 1).
2. **First-release ACI miscovers the final value in the direction Proposition 2 predicts.** With news revisions it undercovers (0.84–0.86); with noise revisions it overcovers (0.93–0.94). The adversary drives its final coverage to 0.00 while first-release coverage looks fine. RA-ACI, delayed ACI and the oracle all sit at 0.90.
3. **Speed after a shift is where RA-ACI wins (H2).** Excess final miscoverage over the 20 periods after the shift:

   | d_K | Delayed ACI | RA-ACI | Oracle |
   |---|---|---|---|
   | 2 | 0.094 ± 0.018 | 0.087 ± 0.016 | 0.086 ± 0.015 |
   | 4 | 0.130 ± 0.016 | 0.092 ± 0.012 | 0.083 ± 0.011 |
   | 8 | 0.236 ± 0.021 | 0.092 ± 0.011 | 0.083 ± 0.009 |

   Delayed ACI degrades linearly in d_K; RA-ACI stays within ~0.01 of the oracle (Fig 2). Fig 3 shows the mechanism: delayed ACI receives a burst of stale misses, overshoots to α ≈ −0.35, and then issues whole-line intervals for dozens of periods.
4. **Stress periods:** every method undercovers in stress (marginal guarantees only). RA-ACI is better than delayed ACI (news 0.745 vs 0.715; noise 0.764 vs 0.727) and close to the oracle (0.748 / 0.768). This motivates the regime-conditional extension.
5. **Fewer degenerate intervals:** share of whole-line intervals at d_K = 8 is 18.8% for delayed ACI, 9.1% for RA-ACI, 6.5% for the oracle.
6. **Interval score:** RA-ACI beats delayed ACI in every cell (e.g., stress/news 4.90 vs 5.29; stress/noise 4.69 vs 5.30). First-release ACI scores best under news revisions only because it is narrower while undercovering, so the score alone should not be the headline metric.
7. **Feedback deficit** (update signal vs oracle, measured on each run's own intervals): RA-ACI's deficit is about 40–45% of delayed ACI's (d_K = 8: 0.017 vs 0.038). Real but moderate; with these revision sizes many revisions still cross the interval boundary.

## Limitations of this phase
- One forecaster, one window length, one revision size (0.6σ). A sweep over revision size is needed to trace the Proposition 2 crossing-rate relation quantitatively.
- The revision-buffered score (S-buffer) and the regime-conditional variant are not implemented yet.
- γ = 0.05 produces many whole-line intervals for all methods; decaying or clipped step sizes should be tested before real data.
- Synthetic d_K ≤ 8 periods; real GDP maturity is ~4–8 quarters, so this range is realistic for quarterly data but short for monthly series.
- Theory fixes from the Phase 1 review were applied on 4 December 2026 (see Phase 2b below).

## Reproduce
```sh
uv venv --python 3.11 ~/.venvs/raoc
uv pip install --python ~/.venvs/raoc/bin/python numpy pandas matplotlib pytest tabulate
~/.venvs/raoc/bin/python -m pytest -q -p no:cacheprovider
~/.venvs/raoc/bin/python scripts/run_synthetic.py --seeds 30 --output artifacts/runs/<new_dir>
~/.venvs/raoc/bin/python scripts/make_synthetic_report.py artifacts/runs/<new_dir>
```
The environment lives outside Google Drive (`~/.venvs/raoc`) so Drive does not sync thousands of package files.

---

# Phase 2b — step sizes, variants, revision-size sweep (4 December 2026)

**Run:** `artifacts/runs/synthetic2b_20261204/` (15,840 rows; `scripts/run_synthetic_2b.py`). Cells: {stable, stress, level shift} × {news, noise}, (K, d_K) ∈ {(2,4), (3,8)}, 30 seeds, T = 400, α* = 0.1. Means over cells and seeds.
**Tests:** 148 pass, adding per-target telescoping and Theorem 2 at every horizon, Lemma 2 with decaying steps, Corollary 1 per group, the buffer method's guarantee, and the Proposition 4 lower bound.

## A. Step size: a genuine trade-off, RA-ACI ahead at every setting

| Step | Whole-line share (RA / delayed) | Post-shift excess miscov. (RA / delayed / oracle) | Stress-period final cov. (RA / delayed) | Interval score (RA / delayed) |
|---|---|---|---|---|
| γ = 0.005 | 0.000 / 0.000 | 0.369 / 0.445 / 0.366 | 0.644 / 0.624 | 5.23 / 5.28 |
| γ = 0.01 | 0.001 / 0.011 | 0.298 / 0.382 / 0.293 | 0.666 / 0.644 | 5.29 / 5.37 |
| γ = 0.02 | 0.016 / 0.045 | 0.200 / 0.271 / 0.190 | 0.698 / 0.675 | 5.25 / 5.35 |
| γ = 0.05 | 0.088 / 0.157 | 0.097 / 0.185 / 0.083 | 0.753 / 0.714 | 5.25 / 5.52 |
| decay 0.05 | 0.022 / 0.058 | 0.167 / 0.252 / 0.172 | 0.704 / 0.682 | 5.29 / 5.41 |
| decay 0.10 | 0.082 / 0.154 | 0.099 / 0.186 / 0.087 | 0.747 / 0.715 | 5.30 / 5.58 |

Smaller steps remove degenerate intervals but slow recovery after shocks; decaying steps do not escape this. RA-ACI beats delayed ACI on every column at every step size and stays within about 0.01 of the oracle. **Pre-registered choice: constant γ = 0.02** (see `docs/protocol.md`).

## B. Variants (γ = 0.02)

| Variant | Final cov. | Stress cov. | Post-shift excess | Interval score |
|---|---|---|---|---|
| RA-ACI | 0.898 | 0.698 | 0.200 | 5.25 |
| RA-ACI + S-buffer | 0.898 | 0.698 | 0.200 | 5.25 |
| RA-ACI, volatility groups | 0.895 | 0.690 | 0.252 | 5.21 |
| RA-ACI + S-buffer + groups | 0.895 | 0.689 | 0.235 | 5.21 |

- **S-buffer gives no measurable change.** It only alters the scores of the d_K − d_1 most recent calibration targets out of a window of 100. It is kept as an appendix variant, not a headline method.
- **Volatility-group RA-ACI does not help in stress periods** and slows post-shift recovery. Its guarantee (Corollary 1) holds, but the proxy (recent scores vs window median) is weak. Appendix only.

## C. Revision-size sweep (Proposition 2, H1), stable cell, K = 2, d_K = 4, γ = 0.02

| Revision sd / innovation sd | E\|R\| | First-release ACI final cov. (news) | Net crossing (news) | First-release ACI final cov. (noise) | Net crossing (noise) |
|---|---|---|---|---|---|
| 0.2 | 0.16 | 0.891 | +0.006 | 0.902 | −0.006 |
| 0.4 | 0.32 | 0.873 | +0.023 | 0.917 | −0.020 |
| 0.6 | 0.48 | 0.837 | +0.059 | 0.934 | −0.038 |
| 0.8 | 0.64 | 0.762 | +0.134 | 0.950 | −0.054 |

The final-vintage gap of first-release ACI tracks the net crossing rate, with sign set by revision type, as Proposition 2 and its remark predict. RA-ACI and delayed ACI stay at 0.896–0.899 throughout.

## Data download status
Philadelphia Fed (RTDSM, SPF) downloads failed from this machine: scripted requests to philadelphiafed.org time out (all URLs, including the home page) and the in-app browser was refused. Files must be downloaded manually into `data/raw/philfed/`. The OECD SDMX endpoint responds (HTTP 200).
