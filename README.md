# Revision-Aware Online Conformal Prediction — replication package

Code, pre-registered protocols and run records for

> Gurung, D., Bhattarai, B. and Thakur, R.N. *Revision-Aware Online Conformal Prediction: Final-Vintage Coverage When Labels Are Released Provisionally and Revised.* Submitted to *Machine Learning* (Springer), 2026.

The paper adds a retroactive correction to online conformal methods (adaptive conformal inference, RA-ACI; online quantile tracking, RA-QT). A label used for calibration may later be revised. When a revision moves it across the boundary of the interval that was issued for it, the procedure cancels the earlier update. The result is a deterministic long-run coverage guarantee for the final vintage without waiting for mature labels. The methods are evaluated under three pre-registered protocols on OECD, US and IMF WEO macroeconomic vintages, Delphi FluView influenza surveillance, a semi-synthetic dose-response study, and Delphi COVIDcast claims-based surveillance in 51 US states.

**Archive:** Zenodo DOI to be added after the first release.

---

## 1. Quick check (about 1 minute, no data download)

```bash
python -m venv .venv && source .venv/bin/activate      # Python 3.10+ (runs used 3.11)
pip install -r requirements.txt
pip install -e .
pytest -q                                              # 472 tests
python scripts/verify_protocols.py                     # checks the pre-registration hashes
```

The tests check, among other things:
- the telescoping identity (Lemma 1) exactly;
- Theorem 1, Theorem 2 (decaying steps), Corollary 1 and the identity of Proposition 2 at every horizon, and Theorem 3 on bounded random and adversarial streams, including from a non-zero starting radius after burn-in;
- the stale-miss overshoot (Proposition 4) exactly over 180 configurations;
- that the AgACI, SAOCP and conformal PID baselines match transcriptions of the authors' reference code to 1e-12;
- that no forecaster or method ever reads a vintage before its release date.

## 2. Repository layout

| Path | Contents |
|---|---|
| `src/raoc/` | The method and baselines: event-time simulator with a lookahead guard (`events.py`), RA-ACI and its first-release / delayed / oracle variants, RA-QT (`rqt.py`), the Kuang (2026), AgACI, SAOCP and PID baselines (`baselines.py`), real-data vintage panels and real-time AR forecasters (`realdata.py`), synthetic generators (`synthetic.py`), metrics (`metrics.py`). |
| `tests/` | The test suite. |
| `scripts/` | Data download (`download_*.py`), one-pass study runners (`run_*.py`), pre-registered analyses (`analyze_*.py`), the Kuang replication check, figures, and `verify_protocols.py`. |
| `docs/protocol.md`, `protocol_v2.md`, `protocol_v3.md` | The three pre-registered protocols, with their dated amendments and deviations appended. |
| `docs/protocol*.sha256` | Hashes recorded when each protocol was frozen or amended. |
| `docs/*_results.md` | Write-ups of each study, written from the run outputs. |
| `docs/theory.md` | Working notes on the theory; the paper contains the authoritative statement of all results. |
| `artifacts/runs/<run>/` | The record of each run: `manifest.json` (protocol hash, source hash, SHA-256 of every raw input file, settings, Python version), `results.md` (all pre-registered tests and descriptive tables), `runs.csv` / `cells.csv(.gz)` (per-series or per-cell summaries), figures and diagnostics. |

## 3. Which run supports which part of the paper

| Paper section | Run directory | Write-up | Protocol |
|---|---|---|---|
| 5.2 Synthetic study | `synthetic_20261204b`, `synthetic2b_20261204`, `explore_rqt_synthetic` | `docs/synthetic_results.md` | design study (not pre-registered) |
| 5.3 OECD G7 — primary, verified baselines | `oecd_20261204d` | `docs/oecd_results.md` | v1, Amendment 1, Deviations 1–2, 4 |
| 5.3 OECD G7 — before Deviation 1 (original AR forecaster) | `oecd_20261204` | | v1, Amendment 1 |
| 5.3 OECD G7 — after Deviation 1, ACI methods only | `oecd_20261204b` | | v1, Deviation 1 |
| 5.3 OECD G7 — before Deviation 4 (unverified baselines) | `oecd_20261204c` | | v1, Deviation 2 |
| 5.3 US — primary | `us_oecdvint_20261204b` | `docs/us_results.md` | v1, Deviation 3 |
| 5.3 US — before Deviation 4 | `us_oecdvint_20261204` | | v1, Deviation 3 |
| 5.4 FluView | `delphi_v2_20261204` | `docs/delphi_results.md` | v2 |
| 5.5 Study B (dose-response) | `dose_v3_20261204` | `docs/v3_results.md` | v3 |
| 5.6 Study A (claims, 51 states) | `covidcast_v3_20261204` | `docs/v3_results.md` | v3 |
| 5.7 IMF WEO | `weo_20261204` | `docs/weo_results.md` | v1, Amendment 2 |
| 5.8 Kuang SPF check, pass 1 (our quantile conventions) | `kuang_spf_20261204` | `docs/kuang_replication.md` | v1, Deviation 5 |
| 5.8 Kuang SPF check, pass 2 (Kuang's conventions) | `kuang_spf_20261204_paperconv` | `docs/kuang_replication.md` | v1, Deviation 6 |

`docs/all_results_summary.md` lists every hypothesis with its verdict.

## 4. Pre-registration record

Each protocol was frozen with a SHA-256 hash before any value of its data was used to compute an interval. Amendments (before any interval was computed) and deviations (after) were appended to the protocol files with dates. Every run manifest also records the protocol hash at the moment it ran.

`scripts/verify_protocols.py` compares every recorded hash with every line-boundary prefix of the current protocol files. 16 of the 18 recorded hashes match a prefix exactly:
- the v1 state at Amendment 1, at Deviation 1, and at every later run;
- the v2 freeze and the v2 run;
- the v3 freeze and both v3 runs.

So those states can be checked byte for byte. Two recorded hashes do not reproduce:
- **The original v1 freeze (`807e9af0…`).** That text is not a prefix of the current `docs/protocol.md`, so it cannot be checked against the published file. The earliest v1 state that does verify is Amendment 1 (`e323dc3a…`). That amendment was made before any interval was computed, and it is the state recorded by the first OECD run.
- **The hash of `src/raoc/*.py` recorded at the v2 freeze (`a6c21575…`).** The source changed afterwards: the v3 loaders and the RA-QT burn-in test were added. Each run manifest records the hash of the source that produced it.

## 5. Full reproduction

Raw data are not redistributed here. Each source is public and is downloaded by a script that records the URL and the SHA-256 of every file in `data/raw/<source>/manifest.json`. Each run manifest records the SHA-256 of every raw file it read, so a fresh download can be checked against the files used in the paper. Data published later may differ from the vintages used here.

| Source | Script | Notes |
|---|---|---|
| OECD STES revisions dataflow (G7 and US vintages) | `scripts/download_oecd.py` | OECD Data Explorer SDMX API |
| IMF World Economic Outlook editions | `scripts/download_weo.py` | via the DBnomics mirror |
| Delphi Epidata FluView (wILI by lag) | `scripts/download_delphi.py` | anonymous access is rate-limited; an optional `DELPHI_API_KEY` environment variable speeds it up |
| Delphi COVIDcast `doctor-visits` | `scripts/audit_covidcast_availability.py`, then `scripts/download_covidcast.py` | the value-blind availability audit is protocol v3 Amendment 0 |
| Philadelphia Fed RTDSM and SPF (Kuang check only) | `scripts/download_philfed.py` | |

Then run each study once into a new directory, and analyse it. The runners refuse to overwrite an existing directory.

```bash
python scripts/run_synthetic.py     --seeds 30 --output artifacts/runs/synthetic_NEW
python scripts/make_synthetic_report.py artifacts/runs/synthetic_NEW
python scripts/run_synthetic_2b.py  --seeds 30 --output artifacts/runs/synthetic2b_NEW
python scripts/run_oecd.py          --output artifacts/runs/oecd_NEW        && python scripts/analyze_oecd.py artifacts/runs/oecd_NEW
python scripts/run_us.py            --output artifacts/runs/us_NEW          && python scripts/analyze_oecd.py artifacts/runs/us_NEW
python scripts/run_weo.py           --output artifacts/runs/weo_NEW         && python scripts/analyze_weo.py artifacts/runs/weo_NEW
python scripts/run_delphi.py        --output artifacts/runs/delphi_NEW      && python scripts/analyze_delphi.py artifacts/runs/delphi_NEW
python scripts/run_dose_response.py --output artifacts/runs/dose_NEW        && python scripts/analyze_dose_response.py artifacts/runs/dose_NEW
python scripts/run_covidcast.py     --output artifacts/runs/covidcast_NEW   && python scripts/analyze_covidcast.py artifacts/runs/covidcast_NEW
python scripts/replicate_kuang_spf.py artifacts/runs/kuang_NEW                # pass 1
python scripts/replicate_kuang_spf.py artifacts/runs/kuang_NEW_paper paper    # pass 2 (Kuang's conventions)
python scripts/plot_covidcast_paper.py artifacts/runs/covidcast_NEW           # Fig. 2 -> artifacts/figures/
python scripts/plot_dose_response_paper.py artifacts/runs/dose_NEW            # Fig. 1 -> artifacts/figures/
```

Running times recorded in the manifests (8 worker processes): synthetic about 2 minutes; OECD, US and WEO under 30 seconds each; FluView about 1 minute; Study B about 10 minutes; Study A about 8 minutes.

**Not included here.** Per-target output files (`targets.csv.gz`, `targets/`, `panels/`) are omitted to keep the repository small; the largest is about 230 MB. They are regenerated exactly by the runners above. All tables in the paper come from the `results.md` files included here.

**Changed for publication.** In `artifacts/runs/covidcast_v3_20261204/manifest.json`, the absolute local path in `data_dir` was replaced by the project-relative path `data/raw/covidcast`. Nothing else in the run records was changed.

## 6. Licence and citation

- Code (`src/`, `scripts/`, `tests/`): MIT licence; see `LICENSE`.
- Documentation, protocols and run records: Creative Commons Attribution 4.0 (CC BY 4.0).

Please cite the paper and the Zenodo archive (`CITATION.cff`).

Contact: Binod Bhattarai (corresponding author), binoth25@gmail.com.
