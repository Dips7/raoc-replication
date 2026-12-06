# Pre-registered protocol — Tier 1 and Tier 2 real-data evaluation

**Frozen:** 4 December 2026, before any real-data file was downloaded or inspected.
**Basis:** synthetic Phases 2 and 2b (`docs/synthetic_results.md`) and theory (`docs/theory.md`).
**Amendment rule:** data-construction details that cannot be known before seeing the files (exact column names, vintage date formats, missing vintages) may be fixed in a dated amendment at the end of this file **before any interval is computed**. Any change to hypotheses, methods, tuning values, samples or metrics after that point is reported as a deviation, with results under both the original and amended choice.

## 1. Methods

| Role | Method | Notes |
|---|---|---|
| **Primary** | RA-ACI, latest-vintage scores (`ra_aci`) | constant γ = 0.02 |
| Baseline (naive) | ACI on first releases (`aci_first`) | same γ |
| Baseline (correct target, slow) | Delayed ACI on mature labels (`aci_mature`) | same γ |
| Baseline (batch, Kuang 2026) | DA, RA, BM, OT | reimplemented; replication check below |
| Baseline (modern online CP) | AgACI, SAOCP, conformal PID on mature labels | if reimplementation matches authors' code |
| Ex-post benchmark | Oracle (mature value at first-release time) | infeasible; computed retrospectively |
| Secondary (appendix) | RA-ACI + S-buffer; group-conditional RA-ACI (volatility proxy) | no gain in synthetic Phase 2b; reported, not tested |

**Step size.** Primary γ = 0.02 (constant). Chosen on synthetic data only: it keeps whole-line intervals below 2% for RA-ACI while retaining most of the recovery speed of γ = 0.05; interval score was flat across γ. Sensitivity (reported, not tested): γ ∈ {0.01, 0.05} and `decay_0.05` (γ_t = 0.05 (1 + t/50)^(-1/2), t counted from the first evaluated target).

**Common settings.** α* = 0.10 (primary); α* = 0.20 (secondary). Initial α_1 = α*. Calibration window: 40 targets for quarterly series, 120 for monthly. Scores are absolute residuals; intervals symmetric around the point forecast.

## 2. Data, targets and vintages

### Tier 1 (primary)
- **Quarterly (Philadelphia Fed RTDSM + SPF):** real GDP (ROUTPUT), nonfarm payroll employment, industrial production, CPI (low-revision control). Target: annualised quarter-on-quarter growth rate computed **within each vintage**. Point forecasts: SPF median, horizons 0 (nowcast) and 1, each with its own α-state.
- **Monthly (ALFRED, needs FRED API key):** PAYEMS, INDPRO, RSAFS (retail sales); UNRATE and CPIAUCSL (low-revision controls). Target: month-on-month growth (UNRATE: level change). Point forecast: real-time AR(p), p ≤ 4 by BIC on the vintage available at issue time, re-estimated each period on a rolling 120-month window.
- **Vintage schedule:**
  - Quarterly: d_k = k quarters, k = 1, …, 5; **mature vintage = 5 quarters after the reference quarter** (captures the first annual revision). Sensitivity: 9 quarters; latest vintage.
  - Monthly: d_k = k months, k = 1, …, 13; **mature = 13 months**. Sensitivity: 25 months; latest vintage.
- **Samples:** evaluation targets 1990Q1–2025Q4 (quarterly) and 1995-01–2025-12 (monthly), or the longest sub-period with complete vintages; the first calibration window before the evaluation start is burn-in. Targets whose mature vintage is not yet published are excluded from final-vintage metrics.
- **OECD (cross-country check, secondary):** `DF_STES_REVISIONS` via the OECD SDMX API, G7 quarterly GDP and monthly industrial production, same rules. Dropped if vintages are incomplete.

### Tier 2 (extension)
IMF WEO vintages (April/October) for Nepal and 10–15 small or pegged economies: annual real GDP growth and CPI inflation, WEO's own projections as point forecasts, d_k in half-years, mature = vintage two years after the reference year. Reported as a coarse-vintage stress test.

### Stress windows (fixed now)
NBER recessions 2001Q2–2001Q4, 2008Q1–2009Q2, 2020Q1–2020Q2; inflation surge 2021Q2–2023Q2 (CPI only). Monthly equivalents use the same months.

## 3. Hypotheses and tests

- **H2 (primary): faster recovery after shocks.** Post-shock excess final miscoverage, defined as mean M^(K) over the first 8 quarters (24 months) from the start of each stress window minus α*, is lower for RA-ACI than for delayed ACI. Unit: series × horizon × episode. Test: one-sided paired sign test and paired mean difference with a moving-block bootstrap CI (block = 8 quarters / 24 months). Success: p < 0.05 on the sign test and a CI excluding 0.
- **H1: the first-release gap has the predicted sign and size.** For each series, classify revisions as news or noise using Mankiw–Shapiro regressions on the pre-evaluation sample (R^(1) on Y^(1) and on Y^(K)). Prediction: first-release ACI undercovers the final value for news series and overcovers for noise series, and its gap equals the net boundary-crossing rate up to the Theorem 1 term. Test: sign agreement across series (binomial), plus the Proposition 2 identity checked numerically.
- **H3: interval score.** RA-ACI's mean interval score against the mature value is no worse than delayed ACI's. Test: Diebold–Mariano per series with HAC variance, Holm correction across series; also the pooled median of per-series differences.
- **H4 (Tier 2): coarse vintages.** RA-ACI is no worse than delayed ACI on final coverage and interval score; benefits shrink as d_K/N grows. Descriptive.
- **Coverage validity (all methods, reported):** final-vintage coverage overall and by stress/calm, first-release coverage, with moving-block bootstrap CIs.

## 4. Metrics
Primary: post-shock excess final miscoverage (H2). Secondary: final-vintage coverage; first-release coverage; interval score vs mature; median width; share of whole-line and empty intervals; net and absolute boundary-crossing rates; recovery time (periods until rolling 8-period final coverage returns within ±10 pp of nominal); α_t paths.

## 5. Replication checks before Tier 1 results
- Kuang (2026) DA/RA/BM/OT on SPF must reproduce the paper's reported coverage (DA 0.800, RA 0.809, BM 0.859, OT 0.839 on their sample) within ±0.02, or the discrepancy is documented.
- `aci_first`, `aci_mature`, `ra_aci` must coincide when K = 1 (already tested on synthetic data).

## 6. What will be reported regardless of outcome
All hypotheses, all series, all sensitivity settings, the synthetic results, and any deviation from this protocol. No series, episode or setting is dropped after outcomes are seen.

## 7. Amendments

### Amendment 1 — OECD data construction (4 December 2026, before any interval was computed)
Made after downloading and inspecting **only** file structure and publication availability (which periods appear in which edition), not values of revisions, forecasts or coverage. Source: OECD STES revisions dataflow (`data/raw/oecd/`, checksums in `manifest.json`), 334 consecutive monthly editions 1999-02 to 2026-11.

1. **Series.** GDP = `B1GQ_Q` (volume), quarterly; industrial production = `PRVM` with activity `BTE` (total industry), monthly; G7 countries. Growth computed within each edition: 400·Δlog (quarterly, annualised), 100·Δlog (monthly).
2. **Clock.** One period = one quarter (GDP) or month (IP). The information set at time s is the latest edition published in the last month of period s.
3. **Vintage schedule.** Publication lags differ by country, so d_1 is set per series as the smallest lag at which at least 95% of targets have a first release (availability only): GDP d_1 = 1 quarter (CAN, FRA, DEU, GBR, USA), 2 (ITA, JPN); IP d_1 = 3 months (FRA, DEU, ITA, JPN, GBR, USA), 4 (CAN). Then d_k = d_1 + (k − 1), with K = 5 (quarterly) and K = 13 (monthly), so the **mature vintage is 4 quarters / 12 months after the first release**. This keeps the protocol's span after first release; for d_1 = 1 it equals the protocol's "5 quarters after the reference quarter". Sensitivity: 8 quarters / 24 months after first release.
4. **Targets.** From the first target whose first release falls in or after the first edition, to the last target whose mature vintage is published. The first calibration window (40 quarterly / 120 monthly targets) is burn-in.
5. **Missing vintages** (≤5% at d_1 by construction): a missing vintage generates no update; the first available vintage plays the first-release role; later corrections are relative to the last observed vintage; targets without a mature value are excluded from final-vintage metrics; missing calibration scores are dropped.
6. **Point forecasts.** OECD has no survey forecasts, so all OECD series use the protocol's ALFRED rule: real-time AR(p), p ≤ 4 by BIC, OLS on the last 40 (quarterly) / 120 (monthly) growth rates of the edition available at time t − 1, iterated to target t.
7. **Interval score with whole-line intervals.** For the interval score only, a whole-line interval is replaced by ŷ ± (largest calibration score in its window); the share of whole-line intervals is reported separately.
8. **Stress episodes.** Only episodes whose start falls in the evaluation sample are used. With burn-in, OECD evaluation starts around 2008–2009, so the H2 unit is series × the 2020 episode (2020Q1 / 2020-01), 14 units. The H2 test is a one-sided sign test across units plus a unit-level bootstrap CI of the mean paired difference (time-block bootstrap is not meaningful for one window per unit).
9. **H1 classification.** On burn-in targets, regress R^(1) = Y^(K) − Y^(1) on Y^(1) and, separately, on Y^(K). Label a series **news** if |t| of the Y^(1) regression is smaller than |t| of the Y^(K) regression, otherwise **noise**. Predicted direction of first-release ACI's final-vintage gap: news → undercover, noise → overcover. Test: binomial sign test across series.
10. **H3 HAC lag:** Newey–West with lag ⌊4(N/100)^{2/9}⌋.
11. **Baselines not yet implemented** at the time of this amendment: Kuang (2026) DA/RA/BM/OT, AgACI, SAOCP, conformal PID. OECD results will be reported first against `aci_first`, `aci_mature` and the ex-post oracle, and labelled as such; the remaining baselines are added before the US Tier 1 run.

## 8. Deviations

### Deviation 1 — stationarity guard for the real-time AR forecaster (4 December 2026)
- **When:** after the first OECD run (`artifacts/runs/oecd_20261204/`, forecaster `ar_bic`) had computed intervals, and after inspecting **point-forecast errors only**; no coverage, interval-score or hypothesis result had been looked at.
- **What was wrong:** at the COVID quarter the BIC-selected AR, fitted on a window whose last observation is an extreme outlier (e.g., GBR 2020Q2 at −91% annualised), had explosive coefficients, so iterated forecasts reached values in the thousands (GBR GDP forecast RMSE 398 vs series sd 11).
- **Change:** among AR(p), p ≤ 4, choose the lowest-BIC model whose fitted polynomial is stationary (all companion eigenvalues inside the unit circle); p = 0 always qualifies (`ar_bic_stationary`). Afterwards forecast RMSE is within 0–20% of each series' sd.
- **Reporting:** primary OECD results use `ar_bic_stationary` (`artifacts/runs/oecd_20261204b/`); results with the original `ar_bic` (`oecd_20261204/`) are reported alongside. Conformal coverage guarantees do not depend on forecast quality; widths and interval scores do.

### Deviation 2 — baseline reimplementations (4 December 2026)
- **When:** baselines were implemented after the OECD hypothesis results (against `aci_first`, `aci_mature`, oracle) had been viewed, as Amendment 1 item 11 announced. Baseline tuning was fixed from the published papers and code descriptions **before** any baseline result was computed, and was not changed afterwards. The first full-baseline run is `artifacts/runs/oecd_20261204c/`.
- **Protocol condition not met:** §1 requires the online CP baselines to match the authors' code. No numerical comparison with the authors' code has been made (their code was not run here), and the Kuang SPF replication (§5) is blocked until the Philadelphia Fed files are available. All baseline results are therefore labelled *reimplementation, unverified* until those checks pass.
- **Choices:** all online baselines use mature labels as they arrive (delayed feedback).
  - **AgACI:** 30-value γ grid, BOA aggregation with pinball loss. Infinite bounds are replaced by ŷ ± 2·(max calibration score).
  - **SAOCP:** SF-OGD experts with lifetime g·2^{v2(t)}, g = 8, coin-betting weights, prior 1/(t²(1+⌊log₂ t⌋)). Scale is √3·max of the first-window scores.
  - **Conformal PID:** 'stationary' configuration: lr = 0.1, C_sat = 5, K_I = 10 × mean burn-in score.
  - **Kuang DA/DS/RA/BM/OT:** expanding windows. OT is exact for quantile-compressed marginals (m = 30).
- **Reporting:** baseline comparisons are descriptive; no pre-registered hypothesis involves them.

### Deviation 3 — US Tier 1 from OECD vintages instead of ALFRED / RTDSM + SPF (4 December 2026)
- **When:** before any US interval was computed. Only file structure and availability of the new files were inspected (one unit and activity per file; 334 editions 1999-02 to 2026-11).
- **Why:** the Philadelphia Fed (RTDSM, SPF) and FRED/ALFRED endpoints time out from this machine, and no FRED API key is available. The OECD STES revisions dataflow carries monthly US vintages of the protocol's monthly series.
- **Substitution:**
  - PAYEMS → `EMP` (persons, total)
  - INDPRO → `PRVM`/`BTE` (already downloaded)
  - RSAFS → `TOVM`/`G47` (retail trade **volume**, not nominal sales)
  - UNRATE → `UNEMP` (% of labour force; target is the level change in percentage points)
  - CPIAUCSL → `CP` (index; low-revision control)
  - Quarterly: real GDP from `B1GQ_Q`. **SPF point forecasts are unavailable**, so quarterly GDP uses the real-time AR rule. This is the same US GDP unit as in the OECD run, repeated here for completeness.
- **Construction:** identical to Amendment 1 and Deviations 1–2. d_1 is chosen by the 95% availability rule and recorded in the manifest. The mature vintage is 4 quarters / 12 months after the first release (equal to the protocol's 5 quarters / 13 months when d_1 = 1). Sensitivity uses 8 quarters / 24 months. Forecaster: `ar_bic_stationary`, with a 40 / 120 window. All Deviation 2 baselines are included. Growth is 100·Δlog (monthly) or 400·Δlog (GDP).
- **Sample and episodes:** editions start in 1999, so after burn-in the evaluation starts around 2009. As in Amendment 1 item 8, only episodes starting in the evaluation sample are used. **H2 units:** the 6 series × the 2020 episode (2020-01 / 2020Q1, 24 months / 8 quarters), plus CPI × the 2021 inflation surge (from 2021-04, 24 months). That gives 7 units, with the same sign test (the smallest attainable p is 1/128) and the same bootstrap CI.
- **H1/H3:** as in Amendment 1, over 6 series.
- **Not possible without RTDSM/SPF:** the Kuang SPF replication (§5) and SPF-based quarterly forecasts. These remain pending, and the US results are labelled "OECD-vintage US Tier 1".

### Deviation 4 — baselines verified against reference code; three corrections (4 December 2026)
- **When:** after the first full-baseline runs (`oecd_20261204c`, `us_oecdvint_20261204`) had been analysed. The corrections came from a line-by-line comparison with the authors' code, read as text and not executed:
  - salesforce/online_conformal `saocp.py`;
  - aangelopoulos/conformal-time-series `core/methods.py`;
  - mzaffran/AdaptiveConformalPredictionsTimeSeries `AgACI/Script/acp_gamma.R`;
  - R package opera `R/BOA.R`.
- **Corrections:**
  1. **AgACI aggregation:** `_BOA` is now a line-by-line port of opera's BOA: per-expert B rounded up to a power of 2, regularised R with the ½(r − ηr² + B₂·1{ηr>½}) term, initial η = 1, w₀ = 1/N. The earlier version used a single global B and an unregularised R. The 30-value γ grid and pinball losses at τ = α/2 and 1−α/2 already matched.
  2. **SAOCP:** its arithmetic now mirrors the reference. SAOCP's coin-betting clip depends on the sign of a quantity that is exactly 0 in exact arithmetic, so summation order matters. Calibration now uses the n_cal = max(10, window − d_K) mature scores available when evaluation starts. The earlier version waited for `window` mature scores, which left 8–10% whole-line intervals at the start of evaluation and penalised SAOCP unfairly.
  3. **Conformal PID:** the first interval now uses q₀ = 0, and the integrator counts misses before the newest feedback event, both as in the reference.
- **Verification:** `tests/test_reference_equivalence.py` transcribes the reference loops. Ours match to 1e-12 in the reference's one-step-ahead setting: SAOCP 6 cases, PID 6 cases (KI ∈ {0, 2}), BOA 6 cases.
  - **Remaining adaptations, reported as such:** delayed mature labels for all three methods. SAOCP's calibration size n_cal (not the reference's DKW rule). PID's KI is scaled by the mean burn-in score; the reference uses data units. AgACI's infinite expert bounds become ŷ ± 2·max score (the reference uses fixed constants ±1000 / −100).
- **Reporting:** corrected runs are `artifacts/runs/oecd_20261204d/` and `artifacts/runs/us_oecdvint_20261204b/`. The earlier runs are kept. RA-ACI and the ACI baselines are unaffected, and no pre-registered hypothesis involves these baselines.

### Amendment 2 — Tier 2 (IMF WEO) data construction (4 December 2026, before any interval was computed)
Made after inspecting **only** the structure of the files: editions available, period ranges, series present and missing cells. No values of forecasts, revisions or errors were inspected.
1. **Source.** imf.org bulk and historical-forecast files time out from this machine. The DBnomics mirror (`api.db.nomics.world`, datasets `IMF/WEO:YYYY-MM`) has 34 editions from 2008-04 to 2025-04, with 2011-10 missing. Raw files and SHA-256 checksums are in `data/raw/weo/`. Variables: real GDP growth `NGDP_RPCH` and CPI inflation `PCPIPCH`, percent.
2. **Countries** (fixed before download): NPL, BTN, BGD, LKA, MDV, JOR, BHR, OMN, QAT, KWT, FJI, MUS, BRB, SEN, CIV.
3. **Clock and vintages.** The clock is annual. The interval for target year t is issued at the edition in force in October t−1, i.e. the latest edition on or before 2011-04 where 2011-10 is missing. The **point forecast** is that edition's projection for year t, one year ahead. Vintage k of target t is the edition in force in October t+k: d = (1, 2), so the **mature vintage is October t+2**, two years after the reference year. Sensitivity: October t+3 (d = (1, 2, 3)). Targets run from 2009 to 2022, or 2021 for the sensitivity span.
4. **Pooling (required by sample size).** Each series has only 14 targets, and a finite α* = 0.10 interval needs at least 9 calibration scores, so per-country RA-ACI is infeasible. For each variable, the 15 countries are pooled into **one stream with one α-state and a pooled calibration set** of absolute errors in percentage points.
   - **Encoding:** each year is a block of 30 slots, 15 countries in the fixed order above plus 15 empty slots. Release lags are 30·d_k + 14, so a vintage of year t is visible to every country in year t+d_k+1 and to none earlier. A unit test checks this.
   - **Settings:** calibration window 5 years (75 pooled scores), with the first 5 target years (2009–2013) as burn-in. Evaluation covers 2014–2022: 135 targets per variable.
   - **Steps:** γ is per target as in the protocol (constant 0.02; sensitivity 0.01, 0.05, decay_0.05).
5. **Missing cells** (only Sri Lanka from 2023-10, both variables) follow Amendment 1 item 5.
6. **Methods.** Same as the US/OECD runs: all ACI variants, the oracle, Kuang DA/DS/RA/BM/OT, AgACI, SAOCP and PID. All are run on the same pooled stream and windows, with Deviation 4 implementations. The appendix variants (buffer, regime) are not run.
7. **H4 (descriptive).** RA-ACI versus delayed ACI on pooled final-vintage coverage and interval score, with per-country coverage reported. 2020 episode: excess final miscoverage over target years 2020–2021 (30 targets), compared across methods with a sign test across countries, reported as descriptive. Theorem 1 bound reported with N = 135, γ = 0.02 and d_K in slot units.

### Deviation 5 — Kuang SPF replication check (§5) with RTDSM vintages; recorded 4 December 2026, before any replication interval was computed

- **Why now:** the Philadelphia Fed site became reachable from this machine; FRED/ALFRED is still unreachable. The replication targets are those of **arXiv:2607.05882v2, Table 2 Panel A**: DA 0.800, RA 0.809, BM 0.859, OT 0.839. These are equal-weighted means over 20 cells: {CPI, EMP, INDPROD, PCE, RGDP} × horizon {0, 1} × {median, mean}. There are 30 SPF origins, from 2018Q3 to 2025Q4, at nominal 90%. Kuang's v3 (14 Nov 2026) drops the SPF exercise, so v2 is the reference.
- **Forecasts (exact):** SPF median and mean files. RGDP `drgdp2/3` and INDPROD `dindprod2/3` (growth files); CPI `CPI2/3` and PCE `PCE2/3` (level files, annualised rates); EMP = `EMP2 − EMP1` (h = 0) and `EMP3 − EMP2` (h = 1), level files, in thousands.
- **Outcomes (substitution):** Kuang uses day-dated ALFRED histories for CPIAUCSL, INDPRO, PCEPI and PAYEMS, and RTDSM for RGDP. We use RTDSM for all five series:
  - `routputMvQd`, `employMvMd` and `iptMvMd` have monthly vintages, each dated the 15th of the vintage month;
  - `cpiQvMd` and `pconQvQd` have quarterly vintages, each dated the 15th of the quarter's middle month.
  - Quarterly values are 3-month averages for monthly series. Growth is annualised q/q, 100[(x_t/x_{t−1})^4 − 1]. EMP is the level change.
  - The first release v is the earliest vintage reporting the target quarter. The later value w is the last vintage dated no later than 180 days after v.
  - **Expected effect:** CPI and PCE get a coarser 180-day value, at most one quarterly vintage step.
- **Origins:** survey quarter Q is dated the 10th of its middle month (an approximation; Kuang's first and last origins are 2018-08-07 and 2025-11-11). Information at origin s is every vintage dated ≤ s. The later value of target u counts as released when D₁(u) + 180 days ≤ s.
- **Methods:** our `raoc.baselines` primitives, at Kuang's windows:
  - DA (|later errors|, conformal rank), DS (signed later errors) and RA (|latest-available errors|): expanding windows from 1996, requiring ≥ 20 errors;
  - BM: 95% component intervals of the early errors and the revisions, using the 40 most recent of each (≥ 20 early, ≥ 12 revisions);
  - OT: `ot_strip` on the 12 most recent of each marginal (exact, no compression).
- **Tolerance:** ±0.02 per method, as in §5. Any discrepancy is documented, not tuned away. Each method is run once in this configuration; nothing is adjusted after the comparison.

### Deviation 6 — second replication pass with Kuang's own quantile conventions (4 December 2026, after the Deviation 5 run)
- **Status:** the Deviation 5 run (`artifacts/runs/kuang_spf_20261204/`) is the protocol result and is kept unchanged. It gave DA 0.809, RA 0.818 (both within ±0.02), DS 0.821, BM 0.931 and OT 0.788 (outside).
- **This pass:** it changes only conventions that differ from the text of arXiv:2607.05882v2, which states them verbatim. Nothing is chosen by fit.
  - **DS** uses Q⁻_{α/2} and Q⁺_{1−α/2} of the empirical distribution, where Q⁻_p = max{z : F̂(z−) ≤ p} and Q⁺_p = min{z : F̂(z) ≥ p}. These replace conformal ranks.
  - **BM** adds the component intervals [Q⁻_{α/4}, Q⁺_{1−α/4}] of the early errors and of the revisions, with the same Q⁻ and Q⁺.
  - **OT** searches every pairwise sum as a left endpoint: an exhaustive finite search, ties broken by width and then by the lower endpoint.
  - DA and RA are unchanged: their ⌈(n+1)β⌉ rank already matches the paper.
- **Data, origins and windows** are as in Deviation 5. The pass runs once, into a new directory, and both passes are reported.
