# Tier 2: IMF WEO, Nepal + 14 small or pegged economies (4 December 2026)

**Status:** one pass under `docs/protocol.md` Amendment 2, pre-registered before any interval was computed. **H4 is descriptive.**
- **Run:** `artifacts/runs/weo_20261204/` → `results.md`, `runs.csv`, `countries.csv`, `targets.csv.gz`, `manifest.json`.
- **Data:** 34 WEO editions (2008-04 to 2025-04, 2011-10 missing) from the DBnomics mirror, because imf.org times out from this machine. Raw files and SHA-256 are in `data/raw/weo/`.
- **Countries:** NPL, BTN, BGD, LKA, MDV, JOR, BHR, OMN, QAT, KWT, FJI, MUS, BRB, SEN, CIV.
- **Variables:** real GDP growth and CPI inflation.
- **Design:**
  - The point forecast is the WEO projection for year t from the October t−1 edition. The first vintage is October t+1 and the mature vintage October t+2.
  - Each series has only 14 target years (2009–2022), so per-country conformal calibration is infeasible. The 15 economies are therefore pooled per variable into one stream, with one α-state and a pooled 5-year window (75 scores).
  - Evaluation covers 2014–2022: 135 targets per variable. γ = 0.02, α* = 0.10.
  - The slot encoding that keeps all countries of a year on the same information set is unit-tested (`tests/test_weo.py`).

## H4: RA-ACI no worse than delayed ACI; benefits shrink as d_K/N grows

| | GDP: RA-ACI | GDP: delayed ACI | CPI: RA-ACI | CPI: delayed ACI |
|---|---|---|---|---|
| Pooled final coverage | **0.748** | 0.696 | **0.815** | 0.800 |
| Mean abs(country cov − 0.90) | 0.152 | 0.204 | 0.112 | 0.113 |
| Mean interval score | 42.1 | 40.9 (diff −1.2, DM p = 0.64) | **16.2** | 17.6 (diff +1.4, DM p = 0.03) |
| 2020–21 excess miscoverage | 0.567 | 0.600 | 0.133 | 0.267 |

- **The H4 comparison holds.** RA-ACI covers more than delayed ACI on both variables. Its interval score is not significantly different on GDP and significantly better on CPI. In 2020–21 it is lower in every country where the two differ: 1 of 1 for GDP and 4 of 4 for CPI. Most countries tie, because each contributes only 2 episode targets.
- **The guarantee is out of reach at this size.** The Theorem 1 bound with N = 135 and a feedback delay of about 44 targets is 1.03, which says nothing. The protocol anticipated this.

## The honest headline: coarse vintages defeat every online method, RA-ACI included
- **Undercoverage.** All online ACI-type methods undercover badly on GDP (0.70–0.75) and moderately on CPI (0.80–0.83). For GDP, the 2020–21 shock produces 67% misses over the two years. A step of γ = 0.02 per target, with 15 targets a year and two-year-late mature feedback, cannot adapt within nine evaluation years.
- **Revisions are not the issue here.** RA-ACI, first-release ACI and the ex-post oracle are almost identical (GDP 0.748 / 0.748 / 0.748; CPI 0.815 / 0.830 / 0.822). WEO revisions to annual growth are small next to one-year-ahead WEO forecast errors, so the delay penalty, not the revision correction, separates RA-ACI from delayed ACI. That is the same lesson as OECD H1.
- **Batch methods do better on GDP.** Kuang's methods use every past error (expanding window):
  - **GDP:** coverage 0.82–0.93, and lower interval scores than RA-ACI (Kuang OT 32.7 vs 42.1, DM p = 0.02).
  - **CPI:** they overcover (0.956–0.985) with interval scores similar to RA-ACI's. BM is significantly worse (p = 0.001).
- **AgACI and SAOCP** are close to RA-ACI on coverage (GDP 0.800 / 0.763; CPI 0.830 / 0.822).
- **Conformal PID diverges** on this short pooled stream: coverage 1.0 with median width 93 pp (GDP) and 128 pp (CPI). It is reported as is, not tuned.
- **Per country:** Nepal's GDP coverage is 0.667 for all ACI variants, against 0.889 for Kuang DA/RA/OT. CPI coverage is 0.778 for RA-ACI. With 9 evaluation years per country, per-country coverage moves in steps of 0.111.

## Sensitivity (reported, not tested)
- **Larger γ** (0.05, or decay from 0.05) does not fix GDP undercoverage for RA-ACI (0.741–0.756). On GDP, first-release ACI benefits more (0.852–0.881). On CPI, RA-ACI improves to 0.837 at γ = 0.05.
- **Mature = October t+3:** coverage RA 0.675 / delayed 0.700 (GDP) and 0.808 / 0.833 (CPI). The ordering between RA-ACI and delayed ACI flips, consistent with longer delays leaving even less feedback in a 9-year sample.

## What this means for the paper
Tier 2 supports the *boundary condition* of the method rather than its advantage. When the stream is short relative to the feedback delay (d_K/N large), no online conformal method, RA-ACI included, recovers nominal coverage after a large shock. A batch quantile over the full error history is the safer choice there. RA-ACI is still no worse than delayed ACI, which is the claim H4 pre-registered. Recommended use in the manuscript: one short subsection plus a table, framed as a stress test that delimits when online revision-aware calibration helps (frequent vintages, N ≫ d_K) and when it doesn't. Nepal is reported, not singled out.

## Caveats
- The DBnomics mirror replaces the IMF's own files. Values should match the IMF's own edition files, but this was not cross-checked because imf.org is unreachable from here.
- Pooling across very different economies (Gulf oil exporters next to South Asian and WAEMU economies) uses one radius in percentage points. Per-country coverage is therefore uneven by construction. Scale-normalised pooling was not pre-registered and was not run.
- With 9 years and one shock, every Tier 2 comparison is low-powered.
