# Why do Kuang's batch methods beat RA-ACI on interval score? (4 December 2026)

**Status:** diagnostic, not pre-registered. This answers the question we expect from a reviewer: *if Kuang OT covers ≥ 0.916 on every US series, has about the same post-shock error, and has a lower interval score than RA-ACI everywhere, what does RA-ACI add?* Scripts: `scripts/diagnose_sharpness.py`, `scripts/diagnose_gamma.py`. Outputs: `artifacts/runs/{us_oecdvint_20261204b,oecd_20261204d}/diagnostics/`. Setting: primary span, α* = 0.10.

## 1. Where the gap comes from
Decomposition of mean interval score (IS) into finite-interval width, miss penalty and the whole-line surrogate:
- **US.** Whole-line intervals explain most of the gap on retail (4.3 of the 5.3 points to OT), IP and CPI. On GDP the gap is in the miss penalty, i.e. how far misses fall outside the interval.
- **OECD.** RA-ACI's finite intervals are wider on average (17.2 vs 10.1), although median widths are close (11.4 vs 10.1). The rolling 40-quarter window keeps COVID-sized scores for ten years, while Kuang's expanding window dilutes them.

## 2. The reviewer's suggested explanations do not close the gap
Median IS ratio to Kuang OT (1 = parity):

| Variant (γ = 0.02) | US | OECD |
|---|---|---|
| RA-ACI (primary) | 1.16 | 1.18 |
| + expanding window | 1.18 | 1.07 |
| + whole-line capped at ŷ ± max score | 1.20 | 1.33 |
| + both | 1.24 | 1.15 |
| Buffer score `S-buffer` (`oecd/us` runs) | same as RA-ACI | same as RA-ACI |

An expanding window helps only for quarterly OECD GDP. Capping whole-line intervals makes IS **worse**: after the cap, misses keep pushing α_t down, and the capped intervals stay wide for longer. The buffer score gives no gain, as in the synthetic study.

## 3. What does explain it: the step size γ
RA-ACI with **γ = 0 and an expanding window is numerically identical to Kuang RA** (same coverage, same IS on every series), which also cross-checks both implementations. So all of the IS gap comes from the adaptive step:

| | US: mean cov. | US: mean abs(cov − 0.90) | US: IS / OT | OECD: mean cov. | OECD: mean abs(cov − 0.90) | OECD: IS / OT | OECD: 2020 excess |
|---|---|---|---|---|---|---|---|
| RA-ACI exp., γ = 0 (= Kuang RA) | 0.882 | 0.024 | 1.00 | 0.856 | 0.046 | 0.98 | 0.433 |
| RA-ACI exp., γ = 0.005 | 0.899 | 0.011 | 1.01 | 0.880 | 0.024 | 0.99 | 0.403 |
| RA-ACI exp., γ = 0.01 | 0.902 | 0.011 | 1.03 | 0.888 | 0.016 | 1.02 | 0.370 |
| RA-ACI exp., γ = 0.02 | 0.904 | 0.008 | 1.18 | 0.900 | 0.007 | 1.07 | 0.305 |
| RA-ACI roll., γ = 0.02 (**primary**) | 0.905 | 0.014 | 1.16 | 0.904 | 0.013 | 1.18 | 0.299 |
| RA-ACI exp., γ = 0.05 | 0.908 | 0.009 | 1.45 | 0.904 | 0.010 | 1.41 | 0.242 |
| Kuang OT | 0.921 | 0.021 | 1 | 0.902 | 0.033 | 1 | 0.340 |

`mean abs(cov − 0.90)` is the mean over series of |final coverage − 0.90|. OT's per-series coverage on OECD ranges from 0.838 to 0.950.

**Reading.** γ moves RA-ACI along a frontier:
- **γ = 0** is a static batch quantile: as sharp as OT, but it undercovers.
- **Small γ (0.005–0.01)** is roughly as sharp as OT (IS ratio 0.99–1.03) and keeps per-series coverage closer to nominal than OT does (0.011–0.024 vs 0.021–0.033).
- **Larger γ** buys faster shock recovery (2020 excess 0.24–0.30 vs OT 0.34 on OECD) and, at γ = 0.02, the tightest coverage. The cost is 7–18% in IS.

The interval score rewards narrow intervals on average, and it penalises the temporary widening that ACI-type feedback produces after a run of misses. That widening is exactly what restores coverage after a shock.

## 4. Answer to the reviewer
1. **RA-ACI vs Kuang is not "sharper vs wider".** Kuang RA *is* RA-ACI with γ = 0. RA-ACI generalises the batch revision-aware quantile with an online feedback loop. That loop delivers what no batch method has: a **deterministic long-run final-vintage coverage guarantee** (Theorem 1) under arbitrary distribution shift, and fast post-shock recovery. Kuang OT is a batch method calibrated over the worst case across couplings of the revision distribution; it has no comparable guarantee under distribution shift. Empirically its per-series coverage ranges from 0.838 to 0.950 across the G7 series.
2. **The IS gap is the price of a chosen adaptation rate, not of revision-awareness.** The primary γ = 0.02 was fixed on synthetic data for shock recovery. At γ ≈ 0.005–0.01, RA-ACI matches OT's interval score and still keeps coverage closer to nominal. The paper should show this frontier, coverage error and post-shock excess against IS as γ varies, with Kuang RA/OT as reference points. It should say plainly that γ was not tuned on these data.
3. **Mature-label online CP (AgACI, SAOCP, PID) on corrected, reference-verified implementations (Deviation 4):**
   - They are sharper than RA-ACI on average, though never significantly.
   - They undercover: OECD GDP/IP 0.832–0.888; US mean 0.867–0.886.
   - They lose the post-shock comparison almost everywhere: RA-ACI has lower 2020 excess in 13/13 units vs AgACI, 12/13 vs SAOCP and 13/14 vs PID on OECD, and in 6/6, 5/5 and 7/7 on US.
   - This is the delayed-feedback penalty that the paper's Proposition 3 predicts, appearing in every method that waits for mature labels.
4. **RA-ACI's telescoping update is a wrapper.** It needs only an α-state updated from per-vintage miss indicators. Any score function, window rule or step-size controller can sit inside it, including AgACI-style γ aggregation over a grid. "RA-AgACI" is the natural answer to "which γ?", and it is a candidate extension that the protocol does not cover.

## 5. Caveats
- The γ sweep and the window/cap variants were run after seeing the results. They are explanatory and must not be presented as a tuned method.
- The IS of whole-line intervals depends on the Amendment 1 surrogate. With a harsher or milder surrogate, the retail and IP numbers move.
- These are AR-forecast results. With SPF forecasts, which have smaller errors, the share of IS due to revisions rises. The SPF check is still blocked on the Philadelphia Fed files.
