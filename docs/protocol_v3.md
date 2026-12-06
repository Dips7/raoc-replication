# Pre-registered protocol v3 (FROZEN 4 December 2026): large-backfill signals and a mechanism test

**Status:** FROZEN 4 December 2026, before any Study A value was downloaded. Binding; SHA-256 in `docs/protocol_v3.sha256`. Where Amendments 0 and 1 (section 7) differ from sections 1–6, the amendments govern. Later changes are deviations.

**What had been inspected before writing it:** availability metadata only.
- For `doctor-visits/smoothed_adj_cli` (state level): the date range 2020-02-01 to 2026-09-17, lags 3–129, and 53 geographies.
- Issue/lag availability for `flusurv`, `chng` and `hhs`.
- No value of any v3 signal has been seen.

**Relation to v1 and v2:** both stand unchanged, including H2 and H1 *not supported* on FluView. v3 is a new confirmatory study. It does not re-test FluView with different settings.

**Why these experiments.** Theorems 1–3 imply something testable: the coverage benefit of retroactive feedback scales with the size of revisions, relative to the delay d_K. FluView revisions turned out small (median |revision| 2–7%, symmetric), so v2 tested the method where it has little to fix. v3 tests it:
- **(A)** where backfill is documented to be large: Delphi's outpatient-claims COVID-like-illness signal, whose early releases are known from the Delphi backfill literature to be revised substantially as claims arrive;
- **(B)** in a controlled dose-response, where revision size is set by design.

This rationale is fixed now, before any value is seen.

## 1. Methods (unchanged from v2)
- **Primary:** RA-QT asym (lr 0.1).
- **Co-primary:** RA-ACI (γ 0.02).
- **Same-family comparators:** delayed, first-release and oracle versions.
- **Other baselines:** Kuang DA/DS/RA/BM/OT, AgACI, SAOCP, PID.
- **Common settings:** α* = 0.10 (0.20 as a sensitivity setting); η fixed at the end of burn-in as in v2. All code is as frozen for v2. Only new data loaders and drivers are added.

## 2. Study A: Delphi `doctor-visits / smoothed_adj_cli` (primary new domain)

**Data**
- **Signal:** percentage of outpatient doctor visits for COVID-like illness, 7-day smoothed and day-of-week adjusted.
- **Geography:** state level; the 50 states + DC (51 series). Territories are excluded.
- **Download:** via the Epidata `covidcast` endpoint with an API key (environment variable only), saved raw with SHA-256.

**Clock and vintages**
- **Clock:** one period is one day. The value for day j is its vintage at lag L, i.e. issue = j + L days.
- **Missing records:** the fallback rule of v2 applies. If the issue for lag L is missing, use the largest available schedule lag < L. If no schedule lag ≤ L is available, the vintage is missing.
- **Schedule (days):** primary (L1, 4, 5, 7, 10, 14, 21, 28, 42, 56), **mature = lag 56**. Sensitivity: add lag 90, mature = 90. Only schedule lags are downloaded.
  - **L1, the first-release lag:** the smallest lag in {1, 2, 3} available for ≥ 90% of state-days in the Phase 0 audit. If L1 < 3, the lags between L1 and 3 are added to the schedule.
  - The metadata reports a minimum lag of 3, so L1 = 3 is expected.
- **Publication timing:** the first release is at lag L1. A record of lag L is usable from day j + L.

**Point forecast**
- Model: AR(p ≤ 7) by BIC, with the stationarity guard, on log(x + 0.01). Window 180 days, one step (one day) ahead.
- Inputs: the as-of values at day j − 1. Day i uses the largest schedule lag ≤ j − 1 − i, with the fallback rule.
- Missing data: rows with missing lags are dropped (common sample). With fewer than 30 complete rows, the forecast is the last as-of value.

**Targets**
- Days 2020-07-01 to 2026-06-20.
- The first 180 targets are burn-in.
- The last target leaves room for lag 90, the longest sensitivity lag, before the final issue, 2026-09-21. The same span is used in both runs.

**Stress episodes** (calendar-defined now, before any data is seen)

| episode | dates |
|---|---|
| winter 2020 | 2020-11-01 to 2021-01-15 |
| Delta | 2021-07-01 to 2021-09-15 |
| Omicron BA.1 | 2021-12-01 to 2022-01-31 |
| BA.5 | 2022-06-15 to 2022-08-15 |
| winter 2022/23 | 2022-11-15 to 2023-01-15 |
| winter 2023/24 | 2023-12-01 to 2024-01-31 |
| winter 2024/25 | 2024-12-01 to 2025-01-31 |
| winter 2025/26 | 2025-12-01 to 2026-01-31 |

Unit = state × episode, giving up to 51 × 8 = 408 units. An episode that falls inside a state's burn-in is dropped.

## 3. Study B: semi-synthetic dose-response on FluView (mechanism test)

**Ground truth.** The v2 FluView lag-26 values for the 11 regions, already downloaded and checksummed. They are used as fixed "final" series y_t.

**Injected backfill.** For revision scale s ∈ {0, 0.1, 0.2, 0.35, 0.5}, using the v2 schedule lags (0, 1, 2, 3, 4, 6, 8, 12) with K = 8:
- Vintage k of week t is v_t^(k) = y_t · (1 − s · b_k · u_t) + e_t^(k), where:
  - b_k = (K − k)/(K − 1) decays linearly from 1 at the first release to 0 at the mature vintage;
  - u_t ~ Uniform(0.5, 1.5) is i.i.d. under-reporting intensity;
  - e_t^(k) ~ N(0, (0.02 y_t)²) for k < K, and 0 for k = K.
- The mature vintage equals y_t exactly.
- Revisions are therefore upward on average with size about s. This mimics reporting-lag backfill.

**Design.**
- 20 seeds (20261204 + r, r = 0..19) × 11 regions × 5 values of s.
- The forecaster, burn-in and window are as in v2. ŷ is computed once per (region, seed, s) panel and shared by all methods.
- **Methods:** the QT asym family (first, mature, RA, oracle), the ACI family (first, mature, RA, oracle) and Kuang OT as a reference.

**Stated simplification.**
- u_t is i.i.d. across weeks. Real reporting delays are serially correlated and surge during epidemic waves.
- Study B is therefore a controlled ablation of revision *magnitude* s. It does not reproduce real wave-clustered backfill, and the paper will say so.

## 4. Hypotheses and tests

**Primary family** (Holm across the four tests H5a, H5b, H2a, H2b):

**H5: final-vintage validity under large backfill (Study A).**
- Measure: per state, the absolute final-vintage coverage error |cov − 0.90| over evaluation days.
- Prediction: lower for the RA method than for its first-release counterpart.
  - (a) RA-QT asym vs first-release QT asym.
  - (b) RA-ACI vs first-release ACI.
- Test: one-sided sign test across the 51 states (ties excluded). The Wilcoxon signed-rank test is also reported.
- Success: Holm-adjusted p < 0.05.

**H2: faster recovery than delayed methods (Study A).**
- Measure: excess final-vintage miscoverage over each episode, delayed − RA, positive favouring RA.
  - (a) RA-QT asym vs delayed QT asym.
  - (b) RA-ACI vs delayed ACI.
- Test: exactly as in v2. One-sided sign test across units, plus a cluster bootstrap over episodes (10,000 draws, seed 20261204).
- Success: Holm-adjusted p < 0.05 **and** a one-sided 95% lower bound > 0.

**Newey–West lag for daily data.** `smoothed_adj_cli` is a 7-day trailing average, so daily forecast errors are strongly autocorrelated. Study A therefore uses NW lag = max(14, ⌊4(N/100)^{2/9}⌋) in all DM tests. Study B (weekly) keeps the v2 rule.

**Secondary (Study A; not in the Holm family):**
- **H3a:** RA-QT asym vs Kuang OT. Non-inferiority on per-state mean interval score: no state significantly worse (DM, Newey–West, Holm across states) and median ratio ≤ 1.
- **H3b:** RA-QT asym vs delayed QT asym. Median ratio < 1 and no state significantly worse.

**H6: mechanism (Study B).**
- Measure, for each (region, seed, s):
  - D1 = |cov_first − 0.90| − |cov_RA − 0.90| (validity gain over first release; QT asym family);
  - D2 = delayed-minus-RA excess miscoverage over the v2 episodes (recovery gain).
- Test: Spearman correlation between s and each of D1, D2 across all region × seed × s cells, one-sided ρ > 0. The p-value comes from a permutation test that shuffles s within region × seed (10,000 permutations).
- Success: p < 0.05 for D1. D2 is reported with the same test, as a secondary result.
- Also reported: the RA-QT final coverage per s. Theorem 3 predicts 0.90 ± (B/(ηN) + (d_K+1)/N) for every s.

**Descriptive (all studies):**
- coverage (final and first-release), worst state/region, median width, whole-line and empty shares;
- recovery time;
- revision size: the distribution of (mature − first release) / first release per state. This checks whether the backfill really is large.

**Sensitivity (reported, not tested):**
- α* = 0.20;
- mature lag 90;
- lr ∈ {0.05, 0.2} and γ ∈ {0.01, 0.05};
- symmetric RA-QT;
- Study A restricted to 2020-07..2023-06, the high-volume COVID period.

## 5. Outcome rules
- Every hypothesis, state, region, episode, seed and setting is reported whatever the outcome.
- If Study A's revisions turn out to be small (median |revision| < 5%), that is reported as is. **No other signal is substituted after the data is seen.**
- One clean pass per study. Fixes after results exist are deviations, and the uncorrected results are kept.

## 6. Implementation (to be written before freezing; the tests must pass first)
- `scripts/download_covidcast.py`: batched, cached, SHA-256 manifest, key read from the environment.
- `src/raoc/realdata.py::covidcast_panel`: daily vintage matrix and as-of series. Tests: no lookahead, fallback rule, issue − day = lag check.
- `scripts/run_covidcast.py` and `scripts/analyze_covidcast.py`: Study A.
- `scripts/run_dose_response.py` and `scripts/analyze_dose_response.py`: Study B. Tests: the mature vintage equals y exactly; s = 0 gives identical first-release and mature vintages up to noise.

## 7. Amendments

### Amendment 0 — Phase 0 availability audit (4 December 2026, pre-freeze, value-blind) — APPROVED 4 December 2026

**What was audited**
- Script `scripts/audit_covidcast_availability.py` requested only `geo_value,time_value,issue,lag` for the 51 states × lags 1–14, 21, 28, 42, 56 and 90.
- Result: 1,476,792 records; 0 issue − day ≠ lag mismatches.
- Summary script: `scripts/summarize_covidcast_audit.py`.

**Findings**

| lag | 2020 | 2021 | 2022 | 2023 | 2024 | 2025 | 2026 |
|---|---|---|---|---|---|---|---|
| 1 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| 2 | 0.01 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| 3 | 0.44 | 0.70 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| 4 | 0.59 | 0.77 | 0.86 | 0.88 | 0.79 | 0.87 | 0.60 |
| 56 | 0.76 | 0.77 | 0.87 | 0.87 | 0.81 | 0.84 | 0.62 |
| 90 | 0.06 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |

(The table gives the share of state-days with a record at exactly that lag.)

- **Lags 1–2 never exist.** Lag 3 exists only until 2021-11-29. From late 2021 the publication lag is 4 days.
- **About 18% of issue dates are missing for all states at once:** 425 of 2,329 issue dates between the first and last issue. These are whole-issue gaps, not state-specific ones.
- **Per-state availability is uniform:** at lag 4 the mean share is 0.803, sd 0.002; at lag 56 it is 0.819. Lowest: `ak` at 0.790.
- **Lag-90 records are essentially absent** after 2020.
- **The first day with ≥ 90% of states at both lag 4 and lag 56** is 2020-05-03. The last day with lag-56 issue room is 2026-07-27.

**Proposed changes to §2 and §4**
1. **L1 = 4.** No lag in {1, 2, 3} meets the ≥ 90% rule over the span; lag 4 is the smallest lag that is consistently published.
   - Primary schedule: **(4, 5, 7, 10, 14, 21, 28, 42, 56)**, K = 9, mature = 56.
2. **The lag-90 sensitivity is infeasible.** With no records, the fallback rule would make it identical to lag 56. It is replaced by **mature = lag 42**, schedule (4, 5, 7, 10, 14, 21, 28, 42).
3. **Target span: 2020-05-04 to 2026-07-27.**
   - The start is 2020-05-03 rounded up to Monday.
   - Burn-in of 180 days puts the first evaluation day at 2020-10-31, so all 8 episodes lie in the evaluation sample.
   - The subperiod sensitivity becomes 2020-10-31 to 2023-06-30.
4. **Download all lags 3–56,** not only the schedule lags. The fallback rule and the forecaster's as-of series need every published lag to be exact. That is about 2,750 requests. Value fields are requested only after the freeze.
5. **No state is excluded.** `ak` is flagged as the thinnest state, though it is at 0.790 vs a median of 0.803. Missing issues are handled by the fallback rule. Any vintage still missing after the fallback is dropped from that target's evaluation, as in v2.

### Amendment 1 — specification details and smoke-test disclosure (4 December 2026, pre-freeze) — APPROVED 4 December 2026

1. **Smoke-test disclosure and Study B seeds.** The Phase 2 smoke test ran Study B on the real FluView truth for regions `nat`, `hhs1`, seeds r = 0, 1, all five s (4 of the 220 originally planned tasks). Its output was seen: D1_qt rose with s (rho 0.98 on 20 cells) and D2_qt fell with s. No design element, hypothesis, measure or test was changed because of it. To keep the confirmatory sample disjoint from what was seen, **the 20 confirmatory seeds are r = 2..21** (seed 20261204 + r). Study A's smoke test used fabricated data only; no Study A value has been seen.
2. **Common random numbers.** In Study B, u_t and the standard-normal noise are drawn once per (region, seed) with `default_rng([20261204 + r, region_index])` and reused for every s. The index convention is k = 0..K−1 with b_k = (K−1−k)/(K−1), i.e. b = 1 at the first release and 0 at the mature vintage (same as section 3 written with k = 1..K).
3. **Study B forecaster details.** AR(p ≤ 4 by BIC as in v2) on log(max(x, 0) + 0.1); as-of input for week i at issue j−1 is the schedule vintage with the largest lag ≤ j−1−i (mature for age ≥ 12). Window and burn-in W = 156 weeks; targets 2010w01–2025w40. Episodes for D2 are the v2 FluView episodes (units with ≥ 5 evaluation weeks).
4. **Study B outputs per (region, seed, s, method):** final coverage, |cov − 0.90|, first-release coverage, whole-line share, mean interval score (finite intervals), mean episode excess miscoverage, number of evaluation weeks; for RA-QT also η, B = max |y − ŷ| over evaluation weeks, and the Theorem 3 total bound 2(B/(ηN) + (d_K+1)/N) with d_K + 1 = 13. Secondary measures D1_aci and D2_aci (ACI family) are reported with the same permutation test, not tested.
5. **Recovery time (Study A, descriptive).** Per state × episode: the number of days from the first evaluation day of the episode until the trailing 28-day mean of final-vintage miscoverage (at least 14 days present) is first within ±0.10 of α. Counted from the first complete 28-day window; NaN if never.
6. **Study A forecaster order:** AR(p ≤ 7) by BIC on log(max(x, 0) + 0.01), as in section 2.
