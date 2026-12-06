# Kuang (2026) SPF replication check (protocol v1 §5; Deviations 5–6)

**Date:** 4 December 2026.
**Reference:** arXiv:2607.05882**v2**, Table 2 Panel A. Kuang's v3, of 14 November 2026, replaced the SPF exercise with CPI/PCE nowcasts, so v2 is the version the protocol refers to.
**Targets:**
- nominal 90%;
- 30 SPF origins, 2018Q3 to 2025Q4;
- 20 cells: {CPI, EMP, INDPROD, PCE, RGDP} × horizon {0, 1} × {median, mean};
- coverage averaged within each cell, then equally across cells.

**Runs:**
- `artifacts/runs/kuang_spf_20261204/`: Deviation 5, our own quantile conventions. This is the protocol result, kept unchanged.
- `artifacts/runs/kuang_spf_20261204_paperconv/`: Deviation 6, Kuang's quantile conventions as stated in v2.

**Script:** `scripts/replicate_kuang_spf.py`.
**Data:** `data/raw/philfed/` (SPF and RTDSM, SHA-256 in `manifest.json`), downloaded with `scripts/download_philfed.py`.

## Result

| method | Kuang v2 | pass 1: our conventions | diff | pass 2: Kuang's conventions | diff | within ±0.02 (pass 2) |
|---|---|---|---|---|---|---|
| DA (direct late, absolute) | 0.800 | 0.809 | +0.009 | 0.809 | +0.009 | ✓ |
| DS (direct late, signed) | 0.790 | 0.821 | +0.031 | 0.798 | +0.008 | ✓ |
| RA (revision-aware, mixed vintages) | 0.809 | 0.818 | +0.009 | 0.818 | +0.009 | ✓ |
| BM (Bonferroni–Makarov) | 0.859 | 0.931 | +0.072 | **0.858** | −0.001 | ✓ |
| OT (exact strip) | 0.839 | 0.788 | −0.051 | 0.788 | −0.051 | ✗ (explained below) |

N = 594 target-origin forecasts, against Kuang's 578. Our sample is slightly larger because RTDSM vintages run to December 2026, so a few more late targets have a 180-day value.

## Reading

1. **DA and RA replicate in both passes.** Our conformal-rank rule ⌈(n+1)β⌉ is the paper's rule.
2. **DS and BM replicate once Kuang's quantile conventions are used.** Those conventions are Q⁻_p = max{z : F̂(z−) ≤ p} and Q⁺_p = min{z : F̂(z) ≥ p}. Our own conventions were more conservative: conformal ranks for DS, and the extreme order statistic for BM's 2.5% tails. This is a difference of definition, not an error.
   - **Consequence for v1:** the Kuang DS and BM baselines in the OECD, US and WEO runs are slightly *wider* than Kuang's own versions, which favours them on coverage and penalises them on interval score. This should be stated in the paper.
3. **OT does not replicate overall (−0.051), and the cause is the outcome data, not the method.**
   - The exhaustive endpoint search gives the same coverage as `ot_strip`, so the search is not the cause.
   - On the three series with **monthly** RTDSM vintages, OT covers **0.844** (Kuang overall: 0.839).
   - The whole shortfall is in **CPI and PCE**, where RTDSM only has **quarterly** vintages: OT covers 0.704 there. With quarterly vintages, the "value 180 days after first release" is often the first quarterly vintage itself. CPI revisions shrink to almost nothing (mean |revision| 0.023 pp). OT uses the **12 most recent** revisions as one marginal of its strip, so a collapsed revision marginal gives too narrow a strip. It misses the 2020–21 inflation surge, and late 2025.
   - Kuang uses day-dated ALFRED histories for CPIAUCSL and PCEPI, which keep the seasonal-factor revisions. ALFRED is unreachable from this machine.
   - DA, DS, RA and BM use either no revision marginal or a 40-observation one, and are unaffected. The other methods also agree with Kuang on CPI/PCE to within about 0.02.

| | BM | DA | DS | OT | RA |
|---|---|---|---|---|---|
| monthly vintages (EMP, INDPROD, RGDP) | 0.869 | 0.819 | 0.797 | **0.844** | 0.833 |
| quarterly vintages (CPI, PCE) | 0.841 | 0.794 | 0.799 | **0.704** | 0.794 |

These figures are descriptive diagnostics computed after the comparison. They are not tests.

## Status of the §5 condition
- **Met for DA, DS, RA and BM** (pass 2), within ±0.02.
- **OT: discrepancy documented** (−0.051). It is attributable to substituting quarterly RTDSM vintages for day-dated ALFRED vintages for CPI and PCE. On series with monthly vintages it agrees with Kuang.
- The v1 baseline results (OECD, US, WEO) can now be described as **"reimplementation, checked against Kuang (2026 v2) on SPF"**, with the OT caveat. They used our own quantile conventions, which make DS and BM slightly conservative.
- **To close the OT item fully:** rerun with ALFRED CPIAUCSL and PCEPI vintages when FRED is reachable (a FRED API key is needed).
