# Protocol v2 results: Delphi FluView wILI (confirmatory)

**Run:** `artifacts/runs/delphi_v2_20261204/`. It was executed once, on 4 December 2026, in 45 s. The full tables are in that run's `results.md`.
**Protocol:** `docs/protocol_v2.md`, frozen, plus Amendments 1 and 2, both made before any interval was computed. There were **no deviations** after the run.
**Data:**
- 11 series: `nat` and `hhs1`–`hhs10`, with lags 0–26.
- Every file is verified against the SHA-256 in `data/raw/delphi/manifest.json`.
- 666 evaluation weeks per region (2012-52 to 2025-40).
- α* = 0.10, mature = lag 12, window 156.

## Summary

| Hypothesis | Verdict | Key numbers |
|---|---|---|
| **H2 (primary)** (a) RA-QT asym recovers faster than delayed QT asym | **NOT SUPPORTED** | RA lower in 46/85 units, Holm p = 0.26; mean diff +0.019, bootstrap LB −0.005 |
| H2 (b) RA-ACI recovers faster than delayed ACI | **NOT SUPPORTED** | RA lower in 56/89, Holm p = 0.019 (passes); mean +0.026 but bootstrap LB −0.008 (fails), so the conjunction fails |
| **H3a** RA-QT asym is non-inferior to Kuang OT on interval score | **SUPPORTED** | median IS ratio 0.886; significantly better in 6/11 regions, worse in 0 |
| **H3b** RA-QT asym is sharper than delayed QT asym | **SUPPORTED** | median ratio 0.884; significantly better in **11/11** regions, worse in 0 |
| H1 news/noise sign of first-release coverage gap | **NOT SUPPORTED** | 6/11 regions matched, binomial p = 0.50 |

**In one sentence:** on FluView, RA-QT delivers on-target final-vintage coverage (0.902; worst region 0.896) with **zero whole-line intervals** and is uniformly sharper than its delayed counterpart, but it shows **no confirmed episode-level recovery advantage**.

The reason for the last point is that the backfill revisions turned out to be **small and not systematically upward**. With revisions this small, waiting for labels costs width, not coverage.

## H2: excess final-vintage miscoverage in stress episodes (delayed − RA; positive favours RA)

| comparison | RA lower | sign p | Holm p | mean diff | bootstrap 95% LB | 95% CI | verdict |
|---|---|---|---|---|---|---|---|
| (a) RA-QT asym vs delayed QT asym | 46/85 | 0.258 | 0.258 | +0.019 | −0.005 | −0.009 to 0.050 | NOT SUPPORTED |
| (b) RA-ACI vs delayed ACI | 56/89 | 0.010 | 0.019 | +0.026 | −0.008 | −0.015 to 0.064 | NOT SUPPORTED |

**How the units work.**
- A unit is region × episode, out of 143. Tied units (identical excess) are excluded from the sign test.
- The bootstrap resamples whole episodes, so it accounts for the strong cross-region correlation within a season.
- That correlation is why (b) passes the sign test but fails the bootstrap. The advantage is concentrated in a few seasons rather than spread across them.

**Mean excess miscoverage by episode** (average over the 11 regions):

| episode | delayed ACI | RA-ACI | delayed QT asym | RA-QT asym | Kuang OT |
|---|---|---|---|---|---|
| COVID 2020-11..24 | 0.049 | **0.004** | 0.121 | 0.082 | 0.030 |
| 2013/14 | 0.095 | 0.088 | 0.082 | 0.069 | −0.016 |
| 2014/15 | 0.276 | 0.191 | 0.258 | 0.239 | 0.070 |
| 2015/16 | 0.036 | 0.108 | 0.062 | 0.056 | −0.094 |
| 2016/17 | 0.309 | 0.244 | 0.264 | 0.212 | 0.010 |
| 2017/18 | 0.186 | 0.296 | 0.231 | 0.264 | 0.088 |
| 2018/19 | 0.101 | 0.108 | 0.062 | 0.095 | −0.016 |
| 2019/20 | 0.381 | 0.270 | 0.381 | 0.374 | 0.192 |
| 2020/21 (no flu season) | −0.100 | −0.100 | −0.100 | −0.100 | −0.100 |
| 2021/22 | 0.082 | 0.153 | 0.049 | 0.095 | −0.029 |
| 2022/23 | 0.140 | **0.004** | 0.186 | 0.043 | −0.055 |
| 2023/24 | 0.270 | 0.192 | 0.056 | 0.095 | −0.022 |
| 2024/25 | 0.419 | 0.355 | 0.497 | 0.381 | 0.160 |

**Reading the episode table.**
- Every online method undercovers at season onset, with excess miscoverage of 0.1–0.4. A one-week-ahead AR on log wILI misses the rapid rise, and that error dominates the revision error.
- The RA versions are lower in most seasons. The largest gains are COVID and 2022/23 for RA-ACI, and 2022/23 and 2024/25 for RA-QT. But in 2017/18 and 2021/22, the RA versions are worse.
- Kuang OT has the lowest excess throughout, but only because it overcovers overall (0.960). Its intervals are much wider: median width 2.32, vs 1.38 for RA-QT asym.

## H3: interval score against the mature value

| region | RA-QT asym | Kuang OT | ratio | Holm p | delayed QT asym | ratio | Holm p |
|---|---|---|---|---|---|---|---|
| nat | 1.698 | 1.882 | 0.902 | 0.061 | 2.004 | 0.847 | <0.001 |
| hhs1 | 1.616 | 1.825 | 0.886 | 0.080 | 1.829 | 0.884 | 0.001 |
| hhs2 | 2.994 | 3.945 | 0.759 | <0.001 | 3.338 | 0.897 | 0.005 |
| hhs3 | 2.141 | 2.621 | 0.817 | 0.001 | 2.549 | 0.840 | <0.001 |
| hhs4 | 2.572 | 2.779 | 0.925 | 0.080 | 2.942 | 0.874 | <0.001 |
| hhs5 | 2.055 | 2.223 | 0.925 | 0.088 | 2.245 | 0.915 | 0.007 |
| hhs6 | 4.075 | 4.512 | 0.903 | 0.080 | 4.338 | 0.939 | 0.007 |
| hhs7 | 2.742 | 3.297 | 0.832 | 0.008 | 3.099 | 0.885 | <0.001 |
| hhs8 | 1.808 | 2.041 | 0.886 | 0.047 | 2.105 | 0.859 | <0.001 |
| hhs9 | 2.153 | 4.572 | 0.471 | <0.001 | 2.694 | 0.799 | <0.001 |
| hhs10 | 2.274 | 3.101 | 0.733 | <0.001 | 2.482 | 0.916 | 0.005 |
| **median** | | | **0.886** | | | **0.884** | |

**Reading the H3 table.** This reverses the v1 OECD/US finding, where Kuang OT was sharper than RA-ACI.
- Here RA-QT asym is never significantly worse than OT and is better in 6 of 11 regions.
- The H3b advantage over delayed QT holds in every region.

## H1: news/noise sign

- Mankiw–Shapiro on burn-in labels classed **7 regions as noise** and **4 as news**.
- The predicted direction of first-release QT's final-vintage coverage gap matched in **6/11** regions (p = 0.50), so there is no evidence for H1.
- The gaps themselves are tiny: |net crossing| ≤ 0.022, and first-release final coverage is 0.886–0.934. There is little for the sign to latch onto.

## All methods (primary setting; evaluation sample, averaged over regions)

| method | final cov | worst region | first-release cov | whole-line | median width | IS ÷ OT (median) | episode excess | recovery (weeks) |
|---|---|---|---|---|---|---|---|---|
| **RA-QT asym** | 0.902 | 0.896 | 0.893 | **0** | 1.377 | 0.886 | 0.146 | 5.2 |
| delayed QT asym | 0.899 | 0.895 | 0.890 | 0 | 1.584 | 0.972 | 0.165 | 6.1 |
| first-release QT asym | 0.902 | 0.886 | 0.903 | 0 | 1.315 | 0.878 | 0.148 | 5.2 |
| oracle QT asym | 0.902 | 0.896 | 0.890 | 0 | 1.328 | 0.851 | 0.148 | 5.2 |
| RA-QT sym | 0.903 | 0.900 | 0.897 | 0 | 1.335 | 0.849 | 0.130 | 4.2 |
| delayed QT sym | 0.899 | 0.896 | 0.897 | 0 | 1.880 | 1.115 | 0.158 | 4.9 |
| **RA-ACI** | 0.902 | 0.896 | 0.900 | 0.010 | 1.244 | 0.882 | 0.147 | 4.9 |
| delayed ACI | 0.896 | 0.889 | 0.896 | **0.117** | 1.409 | 1.115 | 0.173 | 5.7 |
| first-release ACI | 0.903 | 0.878 | 0.900 | 0.001 | 1.300 | 0.852 | 0.143 | 4.8 |
| oracle ACI | 0.901 | 0.898 | 0.897 | 0.003 | 1.245 | 0.846 | 0.151 | 5.3 |
| Kuang RA | 0.912 | 0.883 | 0.912 | 0 | 1.314 | 0.841 | 0.140 | 5.3 |
| Kuang OT | 0.960 | 0.932 | 0.958 | 0 | 2.321 | 1 | 0.017 | 2.0 |
| Kuang BM | 0.978 | 0.962 | 0.978 | 0 | 2.890 | 1.142 | −0.036 | 0.9 |
| AgACI | 0.898 | 0.887 | 0.896 | 0 | 1.334 | 0.888 | 0.176 | 6.1 |
| SAOCP | 0.871 | 0.833 | 0.871 | 0.104 | 1.276 | 1.114 | 0.229 | 6.4 |
| conformal PID | 0.898 | 0.887 | 0.894 | 0 | 2.143 | 1.288 | 0.146 | 5.0 |

## Revision size: (lag 12 − lag 0) / lag 0

| region | n | median | mean | share upward | p10 | p90 | median abs |
|---|---|---|---|---|---|---|---|
| nat | 802 | +0.009 | +0.034 | 0.62 | −0.038 | 0.151 | 0.028 |
| hhs1 | 740 | +0.004 | +0.047 | 0.54 | −0.089 | 0.183 | 0.036 |
| hhs2 | 740 | −0.012 | −0.001 | 0.42 | −0.164 | 0.160 | 0.055 |
| hhs3 | 740 | +0.005 | +0.024 | 0.53 | −0.105 | 0.187 | 0.040 |
| hhs4 | 740 | −0.002 | +0.007 | 0.45 | −0.076 | 0.088 | 0.022 |
| hhs5 | 740 | +0.012 | +0.042 | 0.59 | −0.074 | 0.177 | 0.044 |
| hhs6 | 740 | +0.003 | +0.017 | 0.56 | −0.076 | 0.102 | 0.033 |
| hhs7 | 740 | −0.016 | +0.019 | 0.38 | −0.190 | 0.183 | 0.066 |
| hhs8 | 740 | −0.005 | +0.032 | 0.40 | −0.058 | 0.090 | 0.021 |
| hhs9 | 740 | +0.008 | +0.181 | 0.55 | −0.097 | 0.741 | 0.069 |
| hhs10 | 739 | −0.001 | +0.005 | 0.39 | −0.190 | 0.142 | 0.040 |

**The critique's claim ("revisions are 20–50% of first release and systematically upward") is not borne out.**
- The median absolute revision is 2–7%.
- The median revision is about 0.
- The share of upward revisions ranges from 0.38 to 0.62.
- The only heavy right tail is hhs9 (p90 +74%, mean +18%). It is also the region where RA-QT beats OT by the most (IS ratio 0.47).

## Sensitivity (reported, not tested)

| setting | family | RA lower | mean diff | sign p | cov RA | cov delayed |
|---|---|---|---|---|---|---|
| α* = 0.20 | QT | 73/120 | +0.047 | 0.011 | 0.805 | 0.804 |
| α* = 0.20 | ACI | 59/87 | +0.032 | 0.001 | 0.803 | 0.800 |
| mature lag 26 | QT | 40/99 | −0.018 | 0.978 | 0.900 | 0.898 |
| mature lag 26 | ACI | 50/94 | +0.002 | 0.303 | 0.899 | 0.896 |
| lr 0.05 / γ 0.01 | QT | 31/61 | +0.002 | 0.500 | 0.899 | 0.898 |
| lr 0.05 / γ 0.01 | ACI | 41/68 | +0.013 | 0.057 | 0.900 | 0.897 |
| lr 0.2 / γ 0.05 | QT | 51/108 | +0.014 | 0.750 | 0.902 | 0.896 |
| lr 0.2 / γ 0.05 | ACI | 64/112 | +0.046 | 0.078 | 0.903 | 0.899 |
| symmetric QT | QT | 50/107 | +0.028 | 0.780 | 0.903 | 0.900 |
| symmetric QT | ACI | 56/89 | +0.026 | 0.010 | 0.902 | 0.896 |

**Reading the sensitivity table.**
- The direction mostly favours RA, especially at α* = 0.20, where it is significant by the sign test for both families. But no setting would rescue H2 under the cluster bootstrap. The bootstrap was not computed for sensitivity settings, as pre-specified.
- At mature lag 26, the QT direction reverses.

## Honest reading for the paper

1. **What holds.**
   - Retroactive feedback lets an online method stop waiting for mature labels without losing final-vintage coverage. RA-QT asym and RA-ACI both reach 0.902 overall, with worst regions at 0.896.
   - This removes the **width cost of delay**: 11/11 regions are sharper than the delayed version. It also removes the **whole-line cost** of delayed ACI, which falls from 11.7% to 0% for RA-QT and 1.0% for RA-ACI.
   - This is the practically relevant win on FluView, and it is confirmatory.
2. **What does not hold here.**
   - The pre-registered episode-recovery advantage (H2) is not confirmed. Onset undercoverage is driven by forecast error, which every online method shares, not by revisions.
   - Revisions are small, so first-release feedback performs almost as well as RA. First-release QT asym has IS ratio 0.878 vs 0.886, though its worst-region coverage is 0.886 vs 0.896. The RA advantage over first-release is therefore **robustness of the worst case**, consistent with the guarantee, not average sharpness.
3. **Versus Kuang.** On FluView the online methods are sharper than the batch OT/BM intervals, which overcover (0.96–0.98). This is the opposite of the v1 macro result. The honest framing: the batch methods are conservative, and the online RA methods trade a little onset coverage for much narrower intervals.
4. **RA-ACI vs RA-QT.** RA-ACI was slightly faster to recover on average (4.9 vs 5.2 weeks), and RA-QT symmetric was faster still (4.2). This is consistent with the synthetic results. The primary choice of asymmetric RA-QT is not vindicated on recovery: its advantage is zero whole-line intervals with the same coverage.
5. **H1** (news/noise sign) fails on FluView, as it partly did in v1. The revisions are too small and too symmetric for the sign to show up in coverage.
