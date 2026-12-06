# US Tier 1 from OECD vintages (4 December 2026)

**Status:** one clean pass under `docs/protocol.md`, Deviations 1–3. Deviation 3 was recorded before any US interval was computed. It replaces ALFRED and RTDSM+SPF, which are unreachable from this machine with no FRED key, by OECD monthly US vintages. **Still not done:** the Kuang SPF replication (§5) and SPF-based quarterly forecasts; both need the Philadelphia Fed files. AgACI, SAOCP and PID match the authors' code to 1e-12 in the one-step setting (Deviation 4). The Kuang methods have only been cross-checked internally: RA-ACI with γ = 0 and an expanding window equals Kuang RA exactly.

- **Run (current):** `artifacts/runs/us_oecdvint_20261204b/` → `results.md`, `figures/covid_paths.png`, `diagnostics/`, `manifest.json` (d₁, checksums). AgACI, SAOCP and PID are verified against the authors' code (Deviation 4). `us_oecdvint_20261204` is the earlier, pre-verification run; RA-ACI and hypothesis results are identical in both.
- **Series** (OECD STES revisions, 334 editions 1999-02 to 2026-11):
  - Monthly, 202 evaluation targets each: payroll employment `EMP`, industrial production `PRVM`, retail trade volume `TOVM`, unemployment rate `UNEMP` (level change), CPI `CP` (low-revision control).
  - Quarterly: real GDP `B1GQ_Q`, 68 evaluation targets. This is the same unit as `gdp_USA` in the OECD run.
- **d₁ (95% availability rule):** GDP 1 quarter; employment, unemployment, CPI 2 months; IP 3; retail 4. The mature vintage is 4 quarters / 12 months after the first release.
- **Setting:** γ = 0.02, α* = 0.10, window 40 / 120, forecaster `ar_bic_stationary`.

## Pre-registered hypotheses

| Hypothesis | Result |
|---|---|
| **H2 (primary):** lower post-shock excess final miscoverage than delayed ACI | **Supported.** RA-ACI lower in **6 of 6** non-tied units; CPI 2020 is a tie. Sign test p = 0.016. Mean difference 0.119 (bootstrap 95% CI 0.060–0.179). The units are 6 series × 2020 plus CPI × the 2021 inflation surge (difference 0.083). |
| **H1:** first-release ACI's final-vintage gap has the Mankiw–Shapiro sign | **Supported.** 6 of 6 directions matched, binomial p = 0.016. GDP and retail are classified as news (undercover at 0.882 / 0.881). Employment, IP, unemployment and CPI are classified as noise (cover at or above nominal). Net crossing rates are small (−0.010 to +0.015). |
| **H3:** RA-ACI's interval score is no worse than delayed ACI's | **Supported.** Lower in 6 of 6 series. Significant after Holm in 2 (IP, unemployment), never significantly worse. Delayed ACI's score is 1.85–1.87× RA-ACI's on IP and unemployment. |

Contrast with OECD G7: H1 failed there (9/14) and holds here (6/6). With only 6 series, this is consistent with Proposition 2 but is weak evidence by itself. The sign test cannot do better than p = 1/64.

## All methods (descriptive)

| Method | Mean final cov. | Worst series | Whole-line | Mean episode excess | RA-ACI lower (episode units) | Recovery (mean) |
|---|---|---|---|---|---|---|
| RA-ACI | 0.905 | 0.882 | 0.049 | 0.293 | — | 8.3 |
| Delayed ACI | 0.886 | 0.861 | 0.177 | 0.412 | 6/6 | 12.0 |
| First-release ACI | 0.903 | 0.881 | 0.045 | 0.275 | 1/3 | 8.1 |
| Oracle (ex post) | 0.909 | 0.891 | 0.048 | 0.287 | 0/1 | 8.1 |
| Kuang DA | 0.870 | 0.827 | 0 | 0.376 | 5/6 | 10.4 |
| Kuang DS | 0.867 | 0.832 | 0 | 0.382 | 6/7 | 10.4 |
| Kuang RA | 0.882 | 0.856 | 0 | 0.340 | 4/6 | 9.9 |
| Kuang BM | 0.946 | 0.926 | 0 | 0.215 | 0/3 | 6.9 |
| Kuang OT | 0.921 | 0.916 | 0 | 0.299 | 4/6 | 9.7 |
| AgACI | 0.881 | 0.861 | 0 | 0.418 | 6/6 | 12.0 |
| SAOCP | 0.867 | 0.827 | 0.020 | 0.376 | 5/5 | 10.7 |
| Conformal PID | 0.886 | 0.853 | 0 | 0.430 | 7/7 | 11.4 |

Recovery is measured in periods (quarters for GDP, months otherwise), averaged over episode units.

**Reading.**
- **Coverage.** RA-ACI is the feasible method closest to nominal: mean 0.905, every series within 0.882–0.926. Kuang DA/DS/RA, AgACI, SAOCP and PID undercover on average (0.867–0.886). The worst single series are SAOCP at 0.827 and Kuang DA at 0.827 (unemployment).
- **Kuang OT is the strongest competitor on US data.** It covers 0.916–0.926 on every series and has a lower interval score than RA-ACI in all 6 (2 significant after Holm). Its episode excess is about the same (0.299 vs 0.293), and RA-ACI is lower in only 4 of 6 units.
- **Kuang BM** has the smallest episode excess (0.215), but it overcovers everywhere (mean 0.946).
- **Interval score.** The Kuang batch methods are sharper on every series. Score ratios to RA-ACI are 0.67–0.96, and retail volume shows the largest gap (0.67–0.76). RA-ACI is never significantly better than a Kuang method; Kuang RA is significantly better in 4 series.
- **Mature-label online CP.** AgACI and SAOCP are slightly sharper on average than RA-ACI (RA-ACI lower in 1/6 and 3/6 series; SAOCP significantly better once). They undercover and lose every post-shock comparison: RA-ACI is lower in 6/6, 5/5 and 7/7 units against AgACI, SAOCP and PID. RA-ACI beats PID on score in 6/6 series (4 significant).
- **What this means for the paper.** RA-ACI's distinct contribution is an *online, distribution-free, final-vintage* guarantee with fast recovery, against online baselines and naive or delayed ACI. Against the batch Kuang OT method it trades sharpness for that guarantee. The paper must say this plainly. `docs/sharpness_diagnosis.md` shows that the gap comes from the adaptive step γ: RA-ACI with γ = 0 and an expanding window is Kuang RA, and at γ ≈ 0.005–0.01 it matches OT's score.

## Sensitivity (reported, not tested)

| Setting | RA lower than delayed (H2 units) | Mean diff | Final cov. RA / delayed / first |
|---|---|---|---|
| Primary | 6/7 (1 tie) | 0.119 | 0.905 / 0.886 / 0.903 |
| γ = 0.01 | 5/7 | 0.083 | 0.909 / 0.891 / 0.904 |
| γ = 0.05 | 7/7 | 0.274 | 0.910 / 0.884 / 0.910 |
| decaying γ | 5/7 | 0.113 | 0.906 / 0.900 / 0.910 |
| α* = 0.20 | 6/7 | 0.101 | 0.809 / 0.806 / 0.803 |
| Mature 8q / 24m | 6/7 | 0.137 | 0.902 / 0.864 / 0.905 |

Unlike the OECD G7 run, H2 is not weakened by the longer mature span or by decaying steps.

## Caveats
- There are only 7 episode units, and 6 of them come from one shock (2020). The p-value floor is 1/128.
- Retail is a volume index, not nominal RSAFS. CPI revisions are almost all seasonal-factor updates.
- US GDP duplicates the OECD unit. The quarterly forecasts are AR, not SPF.
- Monthly d₁ follows the OECD edition calendar (end of month), so it is one month longer than the BLS/Fed release lags for employment and IP.

## Reproduce
```sh
~/.venvs/raoc/bin/python -I scripts/download_oecd.py --us-extra
~/.venvs/raoc/bin/python scripts/run_us.py --output artifacts/runs/<new_dir>
~/.venvs/raoc/bin/python scripts/analyze_oecd.py artifacts/runs/<new_dir>
~/.venvs/raoc/bin/python scripts/diagnose_sharpness.py artifacts/runs/<new_dir>
~/.venvs/raoc/bin/python scripts/diagnose_gamma.py artifacts/runs/<new_dir>
```
