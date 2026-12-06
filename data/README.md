# Data

Raw data are not committed. Run the `scripts/download_*.py` scripts (see the top-level README, section 5); they write to `data/raw/<source>/` with a `manifest.json` of URLs and SHA-256 checksums. Each run manifest in `artifacts/runs/` lists the SHA-256 of every raw file it used.
