# All results in one place (updated 4 December 2026)

Every hypothesis tested so far is listed with its verdict, failures included. "Pre-registered" means the protocol was frozen (SHA-256 on file) before any value of that dataset was used to compute an interval. Detailed write-ups are linked in each section.

## Status at a glance

| Protocol | Study | Data | Status | Write-up |
|---|---|---|---|---|
| — (design study) | Synthetic, RA-ACI | simulated | complete | `docs/synthetic_results.md` |
| — (exploratory) | Synthetic, RA-QT | simulated | complete | `scripts/explore_rqt_synthetic.py` |
| v1 (`protocol.md`) | OECD G7 GDP + IP | OECD STES vintages | complete | `docs/oecd_results.md` |
| v1, Deviation 3 | US multi-series | OECD US vintages | complete | `docs/us_results.md` |
| v1, Amendment 2 | IMF WEO, 15 small economies | WEO editions | complete | `docs/weo_results.md` |
| v2 (`protocol_v2.md`) | FluView wILI, 11 regions | Delphi Epidata | complete | `docs/delphi_results.md` |
| v3 (`protocol_v3.md`) | **Study B**: dose-response on FluView | semi-synthetic | **complete** | `docs/v3_results.md` |
| v3 | **Study A**: doctor-visits CLI, 51 states | Delphi Epidata | **complete** | `docs/v3_results.md` |

## Scorecard of hypotheses

| # | Hypothesis | Data | Verdict | Key numbers |
|---|---|---|---|---|
| 1 | H2: RA-ACI recovers faster than delayed ACI after the 2020 shock | OECD G7 | **SUPPORTED** | 13/13 units, p = 0.0001; mean +0.199 (CI 0.140–0.268) |
| 2 | H1: first-release gap has the Mankiw–Shapiro sign | OECD G7 | NOT SUPPORTED | 9/14, p = 0.21 |
| 3 | H3: RA-ACI interval score no worse than delayed ACI | OECD G7 | **SUPPORTED** | 12/14 lower; 6 better, 0 worse (Holm) |
| 4 | H2: as row 1 | US | **SUPPORTED** | 6/6 non-tied units, p = 0.016; mean +0.119 (CI 0.060–0.179) |
| 5 | H1: as row 2 | US | **SUPPORTED** | 6/6, p = 0.016 (smallest attainable p is 1/64) |
| 6 | H3: as row 3 | US | **SUPPORTED** | 6/6 lower; 2 better, 0 worse |
| 7 | H4: RA-ACI no worse than delayed ACI; benefit shrinks as d_K/N grows | WEO | **SUPPORTED (descriptive)** | coverage 0.748 vs 0.696 (GDP), 0.815 vs 0.800 (CPI). All online methods undercover: a boundary case |
| 8 | H2a: RA-QT asym recovers faster than delayed QT asym | FluView | NOT SUPPORTED | 46/85, Holm p = 0.26; bootstrap LB −0.005 |
| 9 | H2b: RA-ACI recovers faster than delayed ACI | FluView | NOT SUPPORTED | 56/89, Holm p = 0.019, but bootstrap LB −0.008 |
| 10 | H3a: RA-QT asym non-inferior to Kuang OT (interval score) | FluView | **SUPPORTED** | median ratio 0.886; 6 better, 0 worse |
| 11 | H3b: RA-QT asym sharper than delayed QT asym | FluView | **SUPPORTED** | median ratio 0.884; 11/11 better |
| 12 | H1: news/noise sign | FluView | NOT SUPPORTED | 6/11, p = 0.50 |
| 13 | **H6: RA validity gain grows with revision size s (D1)** | FluView + injected backfill | **SUPPORTED** | ρ = 0.953, permutation p = 0.0001; 220/220 groups larger at s = 0.5 than at s = 0 |
| 14 | H6 secondary: RA recovery gain grows with s (D2) | FluView + injected backfill | wrong direction (not tested) | ρ = −0.48; delayed QT better by 2 pp at s = 0.5 |
| 15 | **H5a: RA-QT asym closer to 0.90 than first-release QT** | doctor-visits, 51 states | **SUPPORTED** | 40/51 states, Holm p = 8.6 × 10⁻⁵; coverage 0.901 vs 0.884 (worst 0.886 vs 0.788) |
| 16 | **H5b: RA-ACI closer to 0.90 than first-release ACI** | doctor-visits | **SUPPORTED** | 43/51, Holm p = 1.4 × 10⁻⁶; coverage 0.902 vs 0.879 |
| 17 | H2a: RA-QT asym recovers faster than delayed QT asym | doctor-visits | NOT SUPPORTED (wrong direction) | 94/353 units, Holm p = 1; mean −0.017 (CI −0.064 to 0.015) |
| 18 | H2b: RA-ACI recovers faster than delayed ACI | doctor-visits | NOT SUPPORTED (wrong direction) | 114/364, Holm p = 1; mean −0.027 (CI −0.077 to 0.036) |
| 19 | H3a: RA-QT asym non-inferior to Kuang OT | doctor-visits | **SUPPORTED** | median ratio 0.672; 43 better, 0 worse |
| 20 | H3b: RA-QT asym sharper than delayed QT asym | doctor-visits | **SUPPORTED** | median ratio 0.307; 51/51 better |

**Tally of confirmatory tests:** 13 supported (counting WEO H4) and 6 not supported, plus one secondary measure in the wrong direction. Of the 6 failures, 4 are recovery hypotheses on surveillance data (FluView H2a/b, doctor-visits H2a/b) and 2 are the Mankiw–Shapiro sign test (OECD, FluView).

## What holds up across everything

1. **Final-vintage validity: the robust claim.** In every dataset with frequent vintages, RA-ACI and RA-QT cover the final value at nominal level:
   - OECD 0.899/0.909, US 0.905, FluView 0.902, doctor-visits 0.901 (51 states, worst 0.886), Study B 0.892–0.899 at every revision size.
   - Theorem 1 held in all 2,172 synthetic runs, and Theorem 3 held in all 1,100 Study B cells.
   - First-release calibration fails in proportion to revision size. On doctor-visits (median |revision| 22%) it is significantly worse than RA in 40–43 of 51 states (worst state 0.788); in Study B it falls to 0.60, and in the synthetic adversary to 0.00.
2. **The gain scales with revisions, and is negligible without them.** Study B shows it directly (H6), and Study A confirms it on real large backfill (H5). The gain on real data is moderate (1.5–2.3 points of |coverage error| per state), because real revisions are mixed in sign. Revisions were small next to forecast errors in OECD, FluView and WEO, so first-release methods were already near-valid there.
3. **Recovery after shocks: regime-dependent, not general.**
   - Supported on OECD and US, where delayed ACI over-corrected into whole-line intervals after a large shock with long maturity (4 quarters / 12 months). There the win comes from *not waiting*.
   - Not supported on FluView (v2), and not supported on doctor-visits (v3 Study A), where the delayed methods do better in about 3 of 4 episode units. They do it by being far wider: delayed QT's median width is 4.4 times RA-QT's.
   - In Study B, delayed QT recovers slightly *better* as injected revisions grow.
   - The paper should claim recovery only in the regime where it was observed.
4. **Sharpness.**
   - RA-QT asym (v2 onwards) never issues whole-line intervals. It is sharper than delayed QT everywhere tested (doctor-visits: median ratio 0.31, 51/51 states), and sharper than Kuang OT on FluView (v2), doctor-visits (median ratio 0.67, 0 states worse; Kuang methods overcover at 0.95–0.99) and Study B (median OT ÷ RA-QT score ratio 1.01–1.10 for s ≥ 0.1).
   - On OECD/US, Kuang's batch methods were sharper than RA-ACI.
   - RA-ACI's whole-line share grows with revision size (Study B: 0.5% → 16.5%), which argues for QT as the primary host.
5. **Boundary condition.** When the stream is short relative to the feedback delay (WEO, d_K/N large), no online conformal method recovers nominal coverage. Batch methods are safer there.

## Open items
- Kuang SPF replication (v1 protocol §5): **done** (`docs/kuang_replication.md`). DA, DS, RA and BM reproduce Kuang (2026 v2) within ±0.02 using Kuang's quantile conventions. OT is 0.051 low, traced to quarterly RTDSM vintages for CPI/PCE (0.844 on monthly-vintage series vs Kuang's 0.839). Fully closing OT needs ALFRED (a FRED key).
- Proposition 5 (stale-miss overshoot of delayed ACI): **proved** (`docs/theory.md`), checked exactly over 180 configurations (`tests/test_prop5.py`).
