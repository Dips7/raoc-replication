# Pre-registered protocol v2: epidemiological backfill vintages (Delphi FluView)

**Frozen:** 4 December 2026, before any FluView value was downloaded or inspected. SHA-256 is in `docs/protocol_v2.sha256`.
**What had been inspected:** the API's availability only, i.e. which (region, epiweek, issue, lag) records exist, requested with `fields=region,epiweek,issue,lag`. No wILI, ILI or count value has been seen.
**Basis:**
- Method choice: synthetic data only (`docs/rework_plan.md` §2, `scripts/explore_rqt_synthetic.py`).
- Theory: `docs/theory.md` (Theorems 1–3).
- Implementations: the code as of this freeze. The baselines are verified against the authors' code (protocol v1, Deviation 4).

**Relation to v1:** v1 (`docs/protocol.md`) and its results stand unchanged. v2 adds a new domain and a new primary method, so it is a separate confirmatory study.
**Amendment rule:** as in v1. Data-construction details that cannot be known before seeing the files may be fixed in a dated amendment before any interval is computed. Anything else is a reported deviation, with results under both choices.

## 1. Methods

| Role | Method | Settings |
|---|---|---|
| **Primary** | RA-QT, asymmetric (`ra_qt`, sides = asym) | lr = 0.1; η fixed at the end of burn-in as lr × range of visible scores |
| **Co-primary** | RA-ACI (`ra_aci`) | γ = 0.02, calibration window 156 weeks |
| Same family, delayed / naive / oracle | `qt_mature`, `qt_first`, `qt_oracle` (asym); `aci_mature`, `aci_first`, `oracle` | same settings as their RA versions |
| Symmetric RA-QT (secondary) | `ra_qt`, `qt_mature` (sides = sym) | as primary |
| Batch revision-aware (Kuang 2026) | DA, DS, RA, BM, OT | expanding window |
| Online CP on mature labels | AgACI, SAOCP, conformal PID | window 156; SAOCP n_cal = max(10, 156 − d_K) |

Common: α* = 0.10 (primary), 0.20 (secondary). Burn-in is 156 weeks. Scores are absolute residuals on the wILI scale; the asymmetric methods use signed residuals per side.

## 2. Data, targets and vintages
- **Source:** Delphi Epidata `fluview` endpoint (no key), signal **wILI** (weighted influenza-like-illness percentage).
- **Regions:** `nat`, `hhs1` … `hhs10` (11 series).
- **Download:** all records with lag 0, 1, …, 26 per region, saved raw with SHA-256 in `data/raw/delphi/`.
- **Vintages.** The vintage of epiweek j at lag L is the record with issue = j + L. If that record is missing, the record with the largest available lag L′ < L is used instead. Its issue is ≤ j + L, so there is no lookahead. If no record with lag ≤ L exists, the vintage is missing (Amendment 1 item 5 rules apply).
- **Schedule:**
  - Primary: lags (0, 1, 2, 3, 4, 6, 8, 12), K = 8, **mature = lag 12 weeks**.
  - Sensitivity: lags (0, 1, 2, 3, 4, 6, 8, 12, 26), mature = lag 26.
  - A lag-0 record (issue = its own epiweek) is usable from the next issue on.
- **Clock and issue time.** One period is one epiweek. The interval for epiweek j is issued using the information in issues ≤ j − 1.
- **Point forecast** (real-time, rolling):
  - Model: AR(p), p ≤ 4 by BIC with the stationarity guard (v1 Deviation 1), fitted by OLS on log(wILI + 0.1) over the last 156 weeks.
  - Inputs: the as-of values at issue j − 1. The value of week i is its vintage at lag min(j − 1 − i, 26), with the fallback rule above.
  - Forecast: one step ahead, then ŷ_j = exp(f_j) − 0.1.
  - Missing data: the regression uses only rows with all lags present. With fewer than 30 complete rows, ŷ_j is the last available as-of value.
- **Targets.**
  - Primary: epiweeks 2010-01 to 2025-40 (the last epiweek whose lag-12 issue is ≤ 2025-52).
  - Sensitivity span: up to 2025-26.
  - The first 156 targets are burn-in, so evaluation starts around 2012-52.
- **Stress episodes** (calendar-defined, fixed now):
  - The high-season window of each influenza season, epiweeks 48 to 9, for every season whose window lies in the evaluation sample (2013/14 to 2024/25: 12 seasons).
  - The COVID-19 onset window, epiweeks 2020-11 to 2020-24.
  - Unit = region × episode, giving up to 11 × 13 = 143 units.

## 3. Hypotheses and tests

**H2 (primary): faster recovery than delayed methods.**
- Measure: excess final-vintage miscoverage over each episode window, mean M^(K) − α*.
- Prediction: lower for the RA method than for its delayed counterpart.
- Two comparisons, Holm-adjusted:
  - (a) RA-QT asym vs delayed QT asym (`qt_mature`, asym) — primary;
  - (b) RA-ACI vs delayed ACI.
- Test: one-sided paired sign test across units (ties excluded), plus a **cluster bootstrap over episodes**: resample episodes with all their regions, 10,000 draws, seed 20261204, giving a one-sided 95% lower bound on the mean difference.
- Success: Holm-adjusted p < 0.05 **and** a lower bound > 0.

**H3 (interval score): sharpness without whole-line intervals.**
- Measure: per region, the mean interval score against the mature value, with a Diebold–Mariano test, Newey–West lag ⌊4(N/100)^{2/9}⌋, and Holm across the 11 regions.
- **H3a (vs Kuang OT).** RA-QT asym is non-inferior: no region significantly worse **and** a median per-region ratio IS(RA-QT asym) / IS(OT) ≤ 1.
- **H3b (vs delayed QT asym).** Median ratio < 1, and no region significantly worse.

**H1 (news/noise sign).**
- Classification: Mankiw–Shapiro on burn-in targets, per region (v1 Amendment 1 item 9).
- Prediction: first-release QT asym (`qt_first`) undercovers the final value for news regions and overcovers it for noise regions.
- Test: binomial sign test across the 11 regions. First-release ACI is reported as well.

**Reported for every method:**
- final-vintage and first-release coverage;
- per-region |coverage − 0.90|;
- median width, whole-line and empty shares;
- net and absolute boundary-crossing rates;
- recovery time after each episode start (periods until rolling 8-week final coverage is within ±10 pp);
- revision size: the distribution of (lag-12 − lag-0) / lag-0 per region.

The last item is a descriptive check of the critique's claim that backfill revisions are large and upward. It is not a test.

**Sensitivity (reported, not tested):**
- α* = 0.20;
- mature lag 26;
- RA-QT lr ∈ {0.05, 0.2};
- RA-ACI γ ∈ {0.01, 0.05};
- symmetric RA-QT.

## 4. Pre-specified implementation and outputs
- **Code:**
  - `scripts/download_delphi.py` (raw data plus manifest);
  - `src/raoc/realdata.py::delphi_panel` (vintage matrix and as-of series);
  - `scripts/run_delphi.py` → `artifacts/runs/delphi_v2_YYYYMMDD/` (refuses to overwrite);
  - `scripts/analyze_delphi.py`.
- **Tests before the run:** no-lookahead tests for the as-of series and the fallback rule; the existing lag-0 tests.
- **One clean pass.** If code bugs are found after results are seen, they are fixed as deviations, and the uncorrected results are kept.

## 5. Reported regardless of outcome
All hypotheses, regions, episodes and sensitivity settings, plus the revision-size description. Nothing is dropped after outcomes are seen.

## 6. Not covered by v2
The US multi-indicator (bridge / ridge) nowcaster is not part of this protocol. If pursued, it gets its own pre-registered amendment before any nowcast is computed. Tier 2 (WEO) and the v1 results are reported as they stand.

## 7. Amendments

### v2 Amendment 1 — forecaster details (4 December 2026, before any interval was computed; no FluView value inspected)
1. **AR common sample.** BIC compares p = 0..4 on the rows where y_t and all 4 of its lags are finite. Negative as-of values (none expected) are floored at 0 before the log.
2. **Forecast origin.** If the chosen model needs a lag that is missing at the forecast origin, ŷ is the last available as-of value. This is the same fallback as the "< 30 complete rows" rule.
3. **Epiweeks.** Epiweeks follow MMWR (week 1 = the Sunday–Saturday week containing 4 January; 53-week years handled). Every record is checked for issue − epiweek = lag in weeks, and a mismatch aborts.
4. **Download.** The anonymous API rate limit forces batched requests (up to 4 regions × one lag per request), each cached as received in `data/raw/delphi/_parts/`. The content is identical to the per-region queries specified in §2.

### v2 Amendment 2 — download transport and an analysis-script fix (4 December 2026, before any interval was computed)
1. **API key.** The anonymous limit (60 requests per hour) stalled the download. Regions `hhs2`–`hhs10` were therefore fetched with a registered Delphi API key.
   - The key was supplied only through the `DELPHI_API_KEY` environment variable and sent as HTTP Basic auth. It appears in no file.
   - Queries (regions, epiweeks 200901–202552, lags 0–26, fields) and the saved content are unchanged.
   - All 11 files verify against their manifest SHA-256 checksums: `nat` has 21,744 rows; every other region has 19,382; each has lags 0–26.
2. **`scripts/analyze_delphi.py`.** The synthetic smoke test showed that the column `empty` was read as pandas' `DataFrame.empty` attribute. It is now read as `g["empty"]`. No test, threshold or estimand was changed.
