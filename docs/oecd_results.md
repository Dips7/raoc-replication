# OECD G7 real-time evaluation (4 December 2026)

**Status:** secondary cross-country check from `docs/protocol.md`, run under Amendment 1 and Deviations 1–2. The full baseline suite is included: first-release ACI, delayed (mature-only) ACI, the ex-post oracle, Kuang (2026) DA/DS/RA/BM/OT, AgACI, SAOCP and conformal PID. The Kuang SPF replication check (protocol §5) has **not** been run yet because the Philadelphia Fed files could not be downloaded from this machine.

- **Full-baseline run (current):** `artifacts/runs/oecd_20261204d/` → `results.md`, `diagnostics/`. It uses AgACI, SAOCP and PID verified against the authors' code (Deviation 4). It reproduces `oecd_20261204b` exactly for RA-ACI and the ACI baselines, so all hypothesis numbers below are identical. `oecd_20261204c` is the earlier, pre-verification baseline run.
- **Why the Kuang methods are sharper:** see `docs/sharpness_diagnosis.md`.
- **Primary run (before baselines):** `artifacts/runs/oecd_20261204b/` (stationarity-guarded AR forecaster) → `results.md`, `figures/covid_paths.png`.
- **Original-forecaster run:** `artifacts/runs/oecd_20261204/` (protocol's AR without the guard) → `results.md`. Same conclusions; numbers below are from the primary run unless stated.
- **Data:** OECD STES revisions dataflow, 334 monthly editions 1999-02 to 2026-11 (`data/raw/oecd/`, SHA-256 in `manifest.json`). Series: G7 quarterly GDP volume (108 targets, evaluation 2008Q3/Q4–2025Q2/Q3, n = 68 each) and monthly industrial production (322 targets, evaluation 2008-10/11–2025-07/08, n = 202 each).
- **Primary setting:** mature vintage 4 quarters / 12 months after first release; constant γ = 0.02; α* = 0.10; calibration window 40 quarters / 120 months.

## Pre-registered hypotheses

| Hypothesis | Result | Original-forecaster run |
|---|---|---|
| **H2 (primary):** RA-ACI has lower excess final miscoverage than delayed ACI in the 8 quarters / 24 months after the 2020 shock | **Supported.** Lower in 13 of 13 non-tied units (JPN GDP tied); sign test p = 0.0001; mean difference 0.199, bootstrap 95% CI 0.140–0.268 | Supported: 13/13, mean 0.223 (CI 0.158–0.292) |
| **H1:** first-release ACI's final-vintage gap has the sign predicted by the Mankiw–Shapiro label | **Not supported.** 9 of 14 directions matched, p = 0.21. Net crossing rates are tiny (−0.03 to +0.025) because revisions are small relative to forecast errors (see "Reading H1" below) | 9/14, p = 0.21 |
| **H3:** RA-ACI's interval score is no worse than delayed ACI's | **Supported.** Lower mean score in 12 of 14 series; 6 significant after Holm (all IP), none significantly worse | 11/14 lower; 6 better, 0 worse |

## Other findings (primary setting)
- **Coverage:** RA-ACI's mean final-vintage coverage is 0.899 (GDP) and 0.909 (IP) against nominal 0.90, matching the ex-post oracle (0.901 / 0.908). Delayed ACI undercovers (0.859 / 0.884) despite issuing many whole-line intervals (23.5% / 36.6% of periods vs 4.8% / 7.5% for RA-ACI): the stale-miss burst after 2020 pushes it into long stretches of uninformative intervals, followed by misses.
- **Recovery time after 2020** (periods after the first full 8-period window until rolling coverage is within ±10 pp of nominal): RA-ACI 3.1 quarters / 7.6 months; delayed ACI 5.4 quarters / 14.0 months.
- **First-release ACI** behaves almost like RA-ACI here (final coverage 0.889 / 0.913). This is the H1 finding seen from the other side: OECD revisions to growth rates rarely move a value across an interval boundary that is set by much larger forecast errors.
- **Appendix variants:** the buffer score and volatility groups give no consistent gain, as in the synthetic study.

### Reading H1: modest revisions, and RA-ACI still helps
H1 fails because OECD growth-rate revisions are small next to forecast errors, so first-release and final labels rarely fall on opposite sides of an interval boundary. Proposition 2 predicts exactly this: the first-release gap is bounded by 2 f_max E|R|, which is small here. In this regime first-release ACI is already close to valid, so most of RA-ACI's advantage over *delayed* ACI does not come from correcting revisions. It comes from **not waiting**. Delayed ACI receives each label 4 quarters / 12 months late, so after 2020 it absorbs a burst of stale misses and then over-corrects into whole-line intervals: 23.5% / 36.6% of periods, against 4.8% / 7.5% for RA-ACI. RA-ACI keeps the final-vintage guarantee that first-release ACI lacks, at no cost in this low-revision setting. It is the only method that does both. We report H1 as not supported and state that RA-ACI's benefit on OECD data does not depend on revisions being large.

## Comparison with all baselines (primary setting, descriptive)
From `oecd_20261204d/results.md`. These comparisons were not pre-registered as tests.

| Method | Final cov. GDP / IP | Whole-line share | 2020 excess miscov. | RA-ACI lower in 2020 (units) | Mean IS GDP / IP | Recovery q / m |
|---|---|---|---|---|---|---|
| RA-ACI | 0.899 / 0.909 | 0.062 | 0.299 | — | 65.9 / 15.6 | 3.1 / 7.6 |
| Delayed ACI | 0.859 / 0.884 | 0.300 | 0.498 | 13/13 | 75.1 / 23.2 | 5.4 / 14.0 |
| First-release ACI | 0.889 / 0.913 | 0.041 | 0.299 | 4/8 | 64.4 / 16.1 | 3.3 / 7.4 |
| Oracle (ex post) | 0.901 / 0.908 | 0.046 | 0.293 | 1/4 | 66.5 / 15.6 | 3.1 / 7.4 |
| Kuang DA | 0.847 / 0.848 | 0 | 0.471 | 12/12 | 51.0 / 12.8 | 5.6 / 11.6 |
| Kuang DS | 0.853 / 0.847 | 0 | 0.454 | 12/12 | 51.9 / 12.8 | 5.6 / 12.4 |
| Kuang RA | 0.859 / 0.853 | 0 | 0.433 | 11/12 | 50.0 / 12.6 | 5.1 / 11.1 |
| Kuang BM | 0.891 / 0.946 | 0 | 0.302 | 6/10 | 53.6 / 13.7 | 3.9 / 7.9 |
| Kuang OT | 0.874 / 0.929 | 0 | 0.340 | 7/11 | 51.0 / 13.2 | 4.7 / 8.1 |
| AgACI | 0.849 / 0.874 | 0 | 0.489 | 13/13 | 59.3 / 13.5 | 5.4 / 12.6 |
| SAOCP | 0.845 / 0.865 | 0.027 | 0.457 | 12/13 | 52.4 / 13.3 | 5.1 / 11.1 |
| Conformal PID | 0.832 / 0.888 | 0 | 0.516 | 13/14 | 62.9 / 20.7 | 5.7 / 12.6 |

Ties are excluded from the unit counts. The interval score for whole-line intervals uses the Amendment 1 surrogate.

**What this shows:**
- **Coverage.** RA-ACI is the only feasible method within 1 pp of nominal on both GDP and IP. Kuang DA/DS/RA, AgACI and PID undercover by 4–6 pp on at least one series. BM is close on GDP but overcovers IP (0.946), as expected from a conservative bound.
- **Shock response.** RA-ACI has lower 2020 excess miscoverage than every mature-label online method (AgACI 13/13, SAOCP 12/13, PID 13/14) and than Kuang DA/DS/RA (11–12 of 12). Kuang BM and OT are close to RA-ACI here (6/10 and 7/11), at the price of IP overcoverage.
- **Interval score: RA-ACI is not best.** The Kuang methods have lower mean interval scores in nearly every series: DM tests with Holm correction favour Kuang DA in 6 series, DS in 3, RA in 8 and OT in 2, and RA-ACI in none. AgACI and SAOCP have lower mean scores than RA-ACI in 11 of 14 series, but none of the differences is significant after Holm. RA-ACI is significantly better than PID in 5 series. Both AgACI and SAOCP undercover (0.845–0.874). The diagnosis (`docs/sharpness_diagnosis.md`) shows that the gap comes from the adaptive step γ, not from the window or from revision handling. RA-ACI with γ = 0 and an expanding window *is* Kuang RA. At γ ≈ 0.005–0.01, RA-ACI matches OT's score with coverage closer to nominal, and γ = 0.02 trades 7–18% in score for faster shock recovery.

## Why decaying steps weaken H2 (diagnosis, reported not tested)
Under `decay_0.05`, H2 holds in 9/14 units (mean difference 0.071), against 13/13 at constant γ = 0.02. One hypothesis was that the decayed step was already too small by 2020 to react. **The data reject it:** the effective γ at the start of 2020 is 0.036 for GDP and 0.026 for IP, both larger than the primary 0.02. The real cause is that **delayed ACI enters 2020 already widened**:
- Under decay, its mean α_t entering 2020 is 0.048, against 0.143 for RA-ACI.
- Its whole-line share in 2018–19 is 0.46, against 0.018 for RA-ACI. Over the full sample it is 0.60.
- Its 2008–09 stale-miss burst arrived while early steps were large (γ near 0.05) and pushed α deep below zero. The recovery then ran on decayed steps, so it took years.

Delayed ACI therefore meets the 2020 shock with mostly whole-line intervals, which "cover" by construction and shrink its measured excess miscoverage. The smaller H2 gap under decay reflects a delayed-ACI failure mode, not a weakness of RA-ACI. Its final coverage looks fine (0.896), but it gets there by issuing uninformative intervals for most of the sample.

## Sensitivity (reported, not tested)

| Setting | RA lower than delayed (H2 units) | Mean H2 difference | Final cov. RA / delayed / first |
|---|---|---|---|
| Primary (γ 0.02, α* 0.10, 4q/12m) | 13/14 | 0.199 | 0.904 / 0.872 / 0.901 |
| γ = 0.01 | 12/14 | 0.158 | 0.900 / 0.872 / 0.895 |
| γ = 0.05 | 12/14 | 0.205 | 0.908 / 0.880 / 0.904 |
| decaying γ | 9/14 | 0.071 | 0.910 / 0.896 / 0.909 |
| α* = 0.20 (γ 0.02) | 10/14 | 0.092 | 0.795 / 0.784 / 0.791 |
| Mature 8q / 24m after first release | 8/14 | 0.060 | 0.895 / 0.862 / 0.893 |

The H2 advantage is robust to constant step sizes but weaker with decaying steps, at α* = 0.20, and when "mature" means 8 quarters / 24 months. With the longer span, later benchmark revisions are less predictable from early releases, so provisional feedback helps less, while delayed ACI waits even longer.

## Caveats
- One stress episode (2020) per series falls in the evaluation sample, so H2 rests on 14 units from a single, unusually large shock.
- The quarterly evaluation sample is short (68 targets), so the Theorem 1 bound is far from binding; results are empirical.
- AgACI, SAOCP and PID match transcriptions of the authors' code to 1e-12 in the one-step setting (Deviation 4). The remaining adaptations are delayed mature labels, SAOCP's calibration size, PID's KI scaling and AgACI's infinite-bound replacement. Kuang's SPF replication is still pending.
- Deviation 1 (forecaster stationarity guard) was made after intervals were computed but before any coverage result was viewed; both versions are reported and agree.

## Reproduce
```sh
~/.venvs/raoc/bin/python -I scripts/download_oecd.py
~/.venvs/raoc/bin/python scripts/run_oecd.py --output artifacts/runs/<new_dir>            # ar_bic_stationary + all baselines (primary)
~/.venvs/raoc/bin/python scripts/run_oecd.py --output artifacts/runs/<new_dir2> --forecaster ar_bic
~/.venvs/raoc/bin/python scripts/analyze_oecd.py artifacts/runs/<new_dir>
```
