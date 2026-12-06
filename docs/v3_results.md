# Protocol v3 results (4 December 2026)

**Protocol:** `docs/protocol_v3.md`, frozen 4 December 2026 13:23 (+0545), SHA-256 `372c7e355eb94ca1585731c70eae32f6d3b8c4d879320d36ee76b903994c80fd` (`docs/protocol_v3.sha256`). Amendments 0 and 1 were approved before the freeze; there are no deviations so far.

| Study | Status | Run directory |
|---|---|---|
| **B: semi-synthetic dose-response on FluView** | **Complete** (one confirmatory pass) | `artifacts/runs/dose_v3_20261204/` |
| **A: Delphi `doctor-visits/smoothed_adj_cli`, 51 states** | **Complete** (one confirmatory pass) | `artifacts/runs/covidcast_v3_20261204/` |

---

## Study B: semi-synthetic dose-response (mechanism test)

**In one sentence:** retroactive feedback buys final-vintage validity in direct proportion to how much the data are revised (H6, supported, ρ = 0.95). But it does **not** buy faster recovery in stress episodes than simply waiting for mature labels. On that secondary measure, the delayed method does slightly better as revisions grow.

### What was run
- **Truth:** v2 FluView lag-26 wILI for the national series and HHS regions 1–10. These are fixed and already checksummed.
- **Vintages:** injected backfill at the v2 schedule lags (0, 1, 2, 3, 4, 6, 8, 12 weeks). The vintage at stage k is y·(1 − s·b_k·u_t) + noise. Here b_k falls linearly from 1 to 0, u_t ~ U(0.5, 1.5) i.i.d., and the noise is 2% of y. The mature vintage equals y exactly.
- **Scale:** 11 regions × 20 seeds (r = 2..21; seeds 0 and 1 were seen in the smoke test and excluded, Amendment 1) × s ∈ {0, 0.1, 0.2, 0.35, 0.5}, giving **1,100 cells**. The same random draws are used at every s.
- **Per cell:** targets 2010w01–2025w40, of which 661–666 are evaluation weeks after a 156-week burn-in.
- **Forecaster:** real-time AR on log wILI, computed once per cell.
- **Methods:** QT asym (first-release, delayed, RA, oracle), ACI (same four) and Kuang OT. α* = 0.10, lr 0.1, γ 0.02.
- **Compute:** 599 s wall time on 8 workers, run alongside the Study A download.
- **Outputs:**
  - `cells.csv.gz`, `timing.csv`, `results.md`, `manifest.json` (protocol and source SHA-256);
  - figure `fig_dose_response.png`;
  - figure output `artifacts/figures/fig_dose_response.pdf`, made by `scripts/plot_dose_response_paper.py`. It is presentation only, from the same cells.

### H6 (primary for Study B): does the RA advantage grow with revision size?

| measure | role | Spearman ρ (s vs measure) | one-sided permutation p | n | verdict |
|---|---|---|---|---|---|
| **D1_qt** = \|cov_first − 0.90\| − \|cov_RA − 0.90\| | **primary** | **0.953** | **0.0001** | 1100 | **SUPPORTED** |
| D2_qt = delayed − RA episode excess | secondary | −0.482 | 1.000 | 1100 | wrong direction |
| D1_aci (ACI family) | secondary | 0.958 | 0.0001 | 1100 | — |
| D2_aci (ACI family) | secondary | −0.295 | 1.000 | 1100 | wrong direction |

The permutation test shuffles s within each region × seed (10,000 permutations, seed 20261204). p = 0.0001 is the smallest value attainable with 10,000 permutations.

**Robustness of D1 (descriptive):**
- D1 at s = 0.5 exceeds D1 at s = 0 in **220 of 220** region × seed groups.
- D1 is non-decreasing across all five s values in 97.7% of groups.
- At s = 0, D1 = 0.002, essentially nil, as it should be: with no injected backfill, first-release and RA see the same labels up to 2% noise.

### Final-vintage coverage by s (mean ± 95% CI over 220 region × seed groups)

| s | first-release QT | delayed QT | **RA-QT** | oracle QT | first-release ACI | delayed ACI | RA-ACI | Kuang OT |
|---|---|---|---|---|---|---|---|---|
| 0 | 0.900 ± 0.001 | 0.896 ± 0.000 | **0.899 ± 0.000** | 0.899 ± 0.000 | 0.904 ± 0.001 | 0.899 ± 0.001 | 0.902 ± 0.000 | 0.909 ± 0.002 |
| 0.1 | 0.865 ± 0.002 | 0.895 ± 0.001 | **0.897 ± 0.000** | 0.898 ± 0.000 | 0.839 ± 0.002 | 0.901 ± 0.001 | 0.903 ± 0.000 | 0.932 ± 0.002 |
| 0.2 | 0.784 ± 0.005 | 0.893 ± 0.001 | **0.895 ± 0.001** | 0.896 ± 0.001 | 0.744 ± 0.005 | 0.901 ± 0.001 | 0.903 ± 0.000 | 0.941 ± 0.002 |
| 0.35 | 0.675 ± 0.007 | 0.891 ± 0.001 | **0.893 ± 0.001** | 0.893 ± 0.001 | 0.637 ± 0.006 | 0.901 ± 0.001 | 0.901 ± 0.000 | 0.938 ± 0.002 |
| 0.5 | 0.604 ± 0.007 | 0.889 ± 0.001 | **0.892 ± 0.001** | 0.893 ± 0.001 | 0.579 ± 0.006 | 0.901 ± 0.001 | 0.901 ± 0.000 | 0.936 ± 0.002 |

**Reading.**
- **First-release calibration collapses as revisions grow:** it reaches 0.60 (QT) and 0.58 (ACI) at s = 0.5. It calibrates to a label that is biased low, so its intervals sit too low for the final value.
- **RA-QT stays within 0.008 of nominal at every s and tracks the infeasible oracle to within 0.001.**
- **RA-QT's coverage drifts down slightly with s** (0.899 → 0.892). The oracle drifts the same way, so this is not a cost of retroactive feedback. The forecaster's as-of inputs get worse as s grows, and a finite-sample tracking error of that size is allowed by Theorem 3.
- **RA-QT's own first-release coverage falls** (0.897 → 0.523), as it should. RA-QT targets the final value, not the provisional one.
- **Kuang OT overcovers** (0.93–0.94 for s ≥ 0.1).

### Theorem 3 check (RA-QT asym)

| s | max \|cov − 0.90\| over 220 cells | smallest Theorem 3 bound over cells | share of cells within the bound |
|---|---|---|---|
| 0 | 0.010 | 0.066 | 1.000 |
| 0.1 | 0.012 | 0.071 | 1.000 |
| 0.2 | 0.018 | 0.075 | 1.000 |
| 0.35 | 0.024 | 0.076 | 1.000 |
| 0.5 | 0.026 | 0.080 | 1.000 |

The bound 2(B/(ηN) + (d_K+1)/N), with d_K + 1 = 13, holds in **1,100 of 1,100** cells. The worst deviation (0.026) is about a third of the smallest bound in any cell (0.066), so the bound is valid and moderately loose. That matches the synthetic phase.

### The negative secondary result: stress-episode recovery (D2)

Mean excess final-vintage miscoverage over the v2 FluView episodes (positive = undercoverage):

| s | delayed QT | RA-QT | D2_qt (delayed − RA) | share of cells with D2_qt > 0 | delayed ACI | RA-ACI | D2_aci |
|---|---|---|---|---|---|---|---|
| 0 | 0.180 | 0.171 | +0.008 | 0.64 | 0.177 | 0.165 | +0.012 |
| 0.1 | 0.154 | 0.152 | +0.002 | 0.53 | 0.172 | 0.163 | +0.009 |
| 0.2 | 0.122 | 0.131 | −0.008 | 0.31 | 0.168 | 0.167 | +0.000 |
| 0.35 | 0.094 | 0.114 | −0.020 | 0.17 | 0.172 | 0.175 | −0.003 |
| 0.5 | 0.084 | 0.105 | −0.021 | 0.17 | 0.173 | 0.178 | −0.005 |

**Reading this result honestly:**
- **The pre-registered direction fails.** The recovery advantage of RA over delayed feedback does not grow with revision size. It shrinks and reverses: at s = 0.5, D2_qt is negative in all 11 regions (region means −0.002 to −0.034).
- **The effects are small.** They are about 1–2 percentage points of episode miscoverage, against a common baseline of 10–18 points that every method shares, the oracle included.
- **That baseline is the v2 finding again.** Onset undercoverage on FluView is driven by one-week-ahead forecast error at the start of a season. Revisions are not the cause.
- **Why delayed QT gains with s here has not been diagnosed.** The mechanism was not part of the protocol, and no follow-up analysis has been run. We report the fact, not an explanation.
- **Generator limitation.** Study B's u_t is i.i.d. across weeks, so injected revisions are not concentrated in surges. Real backfill is wave-clustered. Under real backfill, the episode comparison is what Study A tests (H2).

### Other descriptive results
- **Whole-line intervals (ACI family) grow with s:**
  - RA-ACI: 0.5% (s = 0), 3.0%, 7.5%, 13.0%, 16.5% (s = 0.5);
  - delayed ACI: 14.8% → 25.7%;
  - first-release ACI and the oracle: ≤ 0.8%.
  - Large revisions feed RA-ACI bursts of retroactive misses that push α below 0. RA-QT asym never issues a whole-line interval, by construction.
- **Sharpness vs Kuang OT:** the median interval-score ratio OT ÷ RA-QT is 1.00, 1.01, 1.05, 1.09 and 1.10 as s rises. RA-QT is increasingly sharper than OT, while OT overcovers.
- **Interval score, RA-QT ÷ first-release QT (median):** 1.00, 0.93, 0.75, 0.59, 0.52. RA-QT ÷ delayed QT: 0.85, 0.91, 0.92, 0.90, 0.88.
- **Runtime per call (mean):**
  - forecaster 0.67 s; Kuang OT 1.76 s (max 4.0 s);
  - each QT/ACI variant 0.14–0.15 s.

### What Study B means for the paper
- **Supported mechanism:** the validity benefit of retroactive feedback scales with revision size, exactly as Theorems 1–3 imply. Near zero without revisions, it reaches 29 points of coverage at s = 0.5. The cost is nil: RA-QT stays at the oracle.
- **Not supported:** the expectation that revision-aware feedback *also* speeds recovery under large revisions, relative to waiting for mature labels. With i.i.d. revisions on FluView, the delayed method is slightly better in episodes as s grows.
- **The honest claim:** RA buys final-vintage *validity* without the delay. It is not a general accelerator of recovery. The OECD/US H2 recovery advantage (v1) came from *not waiting* in a regime where delayed ACI over-corrected into whole-line intervals. Study B uses a d_K of 12 weeks and QT, so that failure mode is absent for delayed QT.

---


## Study A: Delphi `doctor-visits / smoothed_adj_cli`, 51 states (confirmatory)

**In one sentence:** on a signal with genuinely large backfill (median |revision| 22%), retroactive feedback restores final-vintage validity that first-release calibration loses (H5a and H5b, supported). RA-QT is also far sharper than both Kuang OT and delayed QT (H3a and H3b, supported). But RA does **not** recover faster in stress episodes than waiting for mature labels: H2a and H2b are not supported, with the sign going the other way. The delayed methods' small episode advantage comes with intervals about four times wider.

### What was run
- **Data:** 51 states (50 + DC), days 2020-02-01 to 2026-07-27, every lag from 3 to 56.
  - 2,754 requests, about 5.1 million records. SHA-256 per state is in `data/raw/covidcast/manifest.json` and is copied into the run manifest.
- **Integrity check before the run:** value-blind, over all 2,754 parts. Every result code is 1; no response was truncated; issue − day = lag in every record; no duplicate days; no missing values; all 51 combined files match their checksums.
  - Row counts match the pre-freeze availability audit in 815 of 816 overlapping (state, lag) parts.
  - The one mismatch (`sc`, lag 14) is a duplicate in the **audit** file: that part was stored twice when the audit resumed after its DNS failure (1,902 duplicate rows, all in that one part). The download is correct. No Amendment 0 decision used lag 14.
- **Download log (operational, not a deviation):**
  - The download stopped once when the session ended and resumed from the per-request cache.
  - For about 75 minutes, a second copy ran in a user terminal without the API key. It made the same unauthenticated requests to the same public endpoint; the response format is identical, and its parts pass the same checks. The duplicate was stopped, and the remainder was downloaded with the key.
- **Run:** `scripts/run_covidcast.py`, one pass, 472 s on 8 workers, peak RSS 238 MB (parent process). Its manifest records protocol SHA-256 `372c7e35…`.
  - 2,096 evaluation days per state (2020-10-31 to 2026-07-27), after a 180-day burn-in.
  - Schedule (4, 5, 7, 10, 14, 21, 28, 42, 56); mature = lag 56; α* = 0.10.
- **Analysis:** `scripts/analyze_covidcast.py`, 39 s, peak RSS 2.5 GB.
  - Full tables are in `artifacts/runs/covidcast_v3_20261204/results.md`.

### Is the backfill large? Yes, but it is not systematically upward

Revision = (lag 56 − lag 4) / lag 4, per state, over the evaluation days:
- **Size:** the median over states of the median |revision| is **0.217**, so the small-backfill flag (< 5%) is **not** raised. State medians of |revision| range from 0.119 (LA) to 0.538 (AK).
- **Direction:** this is not one-directional under-reporting. The share of upward revisions ranges from 0.08 (MA, consistently revised down) to 0.79 (UT). The median of the per-state signed medians is +0.03.
- **Tails:** heavy right tails in small states (AK, SD, IA), where the first release can be a small fraction of the mature value.
- **Availability:** first-vintage (lag 4) availability is 0.806–0.821 per state, with AK the thinnest. Mature availability is 1.0 after the fallback rule.

This is the regime v3 was designed to test: revisions about 3–10 times larger than in FluView (2–7%).

### Primary family (Holm across H5a, H5b, H2a, H2b)

| hypothesis | comparison | RA better | sign-test p | Holm p | mean diff | other | verdict |
|---|---|---|---|---|---|---|---|
| **H5a** | \|cov − 0.90\|, RA-QT asym vs first-release QT asym (per state) | **40/51** | 2.9 × 10⁻⁵ | **8.6 × 10⁻⁵** | +0.015 | Wilcoxon p < 10⁻⁴; median +0.008 | **SUPPORTED** |
| **H5b** | \|cov − 0.90\|, RA-ACI vs first-release ACI (per state) | **43/51** | 3.4 × 10⁻⁷ | **1.4 × 10⁻⁶** | +0.023 | Wilcoxon p < 10⁻⁴; median +0.018 | **SUPPORTED** |
| H2a | episode excess, delayed − RA (QT asym) | 94/353 | 1.00 | 1.00 | −0.017 | bootstrap LB −0.057; CI −0.064 to 0.015 | NOT SUPPORTED (wrong direction) |
| H2b | episode excess, delayed − RA (ACI) | 114/364 | 1.00 | 1.00 | −0.027 | bootstrap LB −0.071; CI −0.077 to 0.036 | NOT SUPPORTED (wrong direction) |

H5 units are states; positive means RA is closer to 0.90. H2 units are state × episode (408 possible; tied units are excluded). The bootstrap resamples whole episodes with all their states.

**H5, validity:**
- First-release calibration loses validity under this backfill: mean final coverage 0.884 (QT) and 0.879 (ACI), with worst states 0.788 and 0.799 (WA).
- RA restores it: RA-QT 0.901 (worst state 0.886), RA-ACI 0.902 (worst 0.888). That is within 0.001 of the infeasible oracle (0.902 / 0.901).
- **The effect size is moderate,** not dramatic: a mean gain of 1.5–2.3 points of |coverage error| per state. Two reasons:
  - revisions here are mixed in sign, so first-release errors partly cancel over time;
  - in some states the first release overcovers rather than undercovers (AK, KS, PA, VA, WV).

**H2, recovery:**
- The delayed methods have lower episode excess miscoverage in about 3 of every 4 units.
- The gap is concentrated in the first COVID winter and in Omicron BA.1:
  - winter 2020: RA-QT +0.177 vs delayed QT +0.009;
  - Omicron BA.1: +0.118 vs +0.098.
  - From 2022 on, episode excesses are within ±0.06 for every method.
- **Delayed QT does not get this for free.** Its median interval width is **16.4**, against **3.8** for RA-QT, and its interval score is 1.4–7 times RA-QT's in every state (H3b below). Being wide is what keeps it covered through surges. Delayed ACI likewise issues whole-line intervals 46% of the time.
- Recovery time (days until the trailing 28-day coverage is back within ±10 pp) is similar: RA-QT 6.0, delayed QT 5.4, RA-ACI 7.3, delayed ACI 7.4.

### Secondary: interval score (Diebold–Mariano, Newey–West lag 14, Holm across states)

| hypothesis | comparison | median ratio | significantly better | significantly worse | verdict |
|---|---|---|---|---|---|
| **H3a** | RA-QT asym vs Kuang OT | **0.672** | 43/51 | **0** | **SUPPORTED** |
| **H3b** | RA-QT asym vs delayed QT asym | **0.307** | **51/51** | 0 | **SUPPORTED** |

- **Against Kuang OT:** RA-QT's interval score is lower in 50 of 51 states. The only exception is NY, with ratio 1.11, not significant (Holm p = 0.15).
- **Kuang OT overcovers heavily,** at 0.984 on average with a median width of 7.9. The batch Kuang methods all overcover on this signal (DA 0.964, DS 0.951, RA 0.968, BM 0.991, OT 0.984).

### All methods (descriptive)

| method | final cov | worst state | mean \|dev\| | whole-line | median width | IS ÷ OT | episode excess | recovery (days) |
|---|---|---|---|---|---|---|---|---|
| **RA-QT asym** | **0.901** | 0.886 | 0.005 | **0** | 3.76 | **0.67** | 0.029 | 6.0 |
| delayed QT asym | 0.898 | 0.871 | 0.013 | 0 | 16.38 | 2.36 | 0.012 | 5.4 |
| first-release QT asym | 0.884 | 0.788 | 0.020 | 0 | 2.98 | 0.66 | 0.066 | 10.0 |
| oracle QT asym | 0.902 | 0.890 | 0.004 | 0 | 2.95 | 0.60 | 0.032 | 5.9 |
| RA-QT sym | 0.900 | 0.886 | 0.005 | 0 | 3.27 | 0.65 | 0.023 | 6.3 |
| RA-ACI | 0.902 | 0.888 | 0.005 | 0.158 | 0.92 | 0.59 | 0.040 | 7.3 |
| delayed ACI | 0.903 | 0.881 | 0.006 | 0.464 | 0.92 | 0.80 | 0.013 | 7.4 |
| first-release ACI | 0.879 | 0.799 | 0.028 | 0.087 | 1.05 | 0.57 | 0.090 | 12.5 |
| oracle ACI | 0.901 | 0.888 | 0.003 | 0.094 | 1.00 | 0.52 | 0.040 | 7.6 |
| Kuang DA / DS / RA | 0.964 / 0.951 / 0.968 | ≥ 0.913 | 0.05–0.07 | 0 | 4.7–5.2 | 0.75–0.77 | −0.01 to 0.01 | 6.5–8.4 |
| Kuang BM / OT | 0.991 / 0.984 | ≥ 0.944 | 0.08–0.09 | 0 | 10.0 / 7.9 | 1.20 / 1.00 | −0.07 / −0.05 | 1.1 / 2.0 |
| AgACI | 0.903 | 0.853 | 0.010 | 0 | 1.32 | 0.68 | 0.070 | 9.8 |
| SAOCP | 0.863 | 0.813 | 0.038 | 0.002 | 1.35 | 0.61 | 0.155 | 18.5 |
| conformal PID | 0.938 | 0.890 | 0.038 | 0 | 22.10 | 2.90 | −0.016 | 4.8 |

The ACI-family median widths are computed over finite intervals only, so they are not comparable with the QT widths. Interval scores (IS ÷ OT) exclude whole-line intervals.

**Reading:**
- **RA-QT asym is the only feasible method that is at once:** within 0.018 of nominal in every state (0.886–0.918), never whole-line, and sharper than Kuang OT.
- **Its first-release coverage is 0.890.** It targets the final value, as it should.
- **RA-ACI is also valid,** but issues whole-line intervals 16% of the time.
- **AgACI** is valid on average, but its worst state is 0.853.
- **SAOCP undercovers** (0.863).

### Sensitivity (reported, not tested)

| setting | H5 RA better (QT / ACI) | H2 RA better (QT / ACI) | RA coverage (QT / ACI) |
|---|---|---|---|
| α* = 0.20 | 41/50 / 38/51 | 122/399 / 119/400 | 0.803 / 0.803 |
| mature lag 42 | 37/50 / 45/50 | 117/357 / 102/357 | 0.902 / 0.902 |
| lr 0.05 / γ 0.01 | 34/51 / 46/51 | 85/341 / 127/334 | 0.905 / 0.903 |
| lr 0.2 / γ 0.05 | 43/51 / 47/51 | 90/364 / 120/362 | 0.901 / 0.901 |
| symmetric QT | 40/50 / 43/51 | 82/355 / 114/364 | 0.900 / 0.902 |
| subperiod to 2023-06-30 | 39/51 / 47/51 | 61/219 / 86/218 | 0.907 / 0.910 |

**Both conclusions hold in every sensitivity setting:**
- **H5 holds everywhere:** RA is better in 34–47 states per setting, with p ≤ 0.012.
- **H2 fails everywhere,** in the same direction: delayed is better in 61–77% of non-tied units.

### What Study A means for the paper
1. **Final-vintage validity under real, large backfill is now confirmed on 51 independent series.** Together with Study B's dose-response, this is the paper's central empirical claim: retroactive feedback gives final-vintage validity without waiting for maturity, and the benefit appears when revisions are large.
2. **Sharpness: the strongest real-data result for RA-QT.** Its intervals are about a third of delayed QT's interval score and two thirds of Kuang OT's, with no state worse, while Kuang's batch methods overcover at 0.95–0.99.
3. **Recovery after shocks is not an advantage of RA on surveillance data.** This replicates v2 (FluView) and Study B. On these data the delayed methods ride out surges by being much wider. The OECD/US recovery result (v1) remains, but it should be presented as specific to the regime where delayed ACI collapses into whole-line intervals after a macro shock. It is not a general property.

**Deviations:** none. **Amendments after the freeze:** none.
