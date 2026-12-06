"""Download OECD STES revisions (original-release) data for G7 GDP volume and production volume.

Source: OECD Data Explorer SDMX API, dataflow OECD.SDD.STES/DSD_STES_REVISIONS@DF_STES_REVISIONS.
Writes gzip-compressed CSVs to data/raw/oecd/ and a manifest with SHA-256 checksums.
Existing files are never overwritten (delete them by hand to refresh).
"""
from __future__ import annotations

import gzip
import hashlib
import json
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "raw" / "oecd"
BASE = "https://sdmx.oecd.org/public/rest/data/OECD.SDD.STES,DSD_STES_REVISIONS@DF_STES_REVISIONS,"
G7 = ["CAN", "FRA", "DEU", "ITA", "JPN", "GBR", "USA"]
SERIES = {"gdp": ("Q", "B1GQ_Q"), "ip": ("M", "PRVM")}
# US Tier 1 substitute for ALFRED (Deviation 3): monthly vintages of the protocol's other series.
US_EXTRA = {"emp": ("M", "EMP"), "retail": ("M", "TOVM"), "cpi": ("M", "CP"), "unemp": ("M", "UNEMP")}


def fetch(url: str, tries: int = 3) -> bytes:
    req = urllib.request.Request(url, headers={
        "Accept": "application/vnd.sdmx.data+csv; charset=utf-8",
        "User-Agent": "raoc-research-script/0.1"})
    for i in range(tries):
        try:
            with urllib.request.urlopen(req, timeout=300) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001
            print(f"  attempt {i + 1} failed: {e}", flush=True)
            time.sleep(10 * (i + 1))
    raise RuntimeError(f"failed: {url}")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    man_path = OUT / "manifest.json"
    manifest = json.loads(man_path.read_text()) if man_path.exists() else {"files": {}}
    jobs = [(n, f, m, a) for n, (f, m) in SERIES.items() for a in G7]
    if "--us-extra" in sys.argv:
        jobs += [(n, f, m, "USA") for n, (f, m) in US_EXTRA.items()]
    for name, freq, measure, area in jobs:
        if True:
            fn = OUT / f"{name}_{area}.csv.gz"
            if fn.exists():
                print(f"skip existing {fn.name}")
                continue
            url = f"{BASE}/{area}.{freq}.{measure}..."
            print(f"get {fn.name}", flush=True)
            raw = fetch(url)
            if not raw.startswith(b"DATAFLOW"):
                sys.exit(f"unexpected response for {url}: {raw[:200]!r}")
            fn.write_bytes(gzip.compress(raw, mtime=0))
            manifest["files"][fn.name] = {
                "url": url, "bytes_uncompressed": len(raw),
                "sha256_uncompressed": hashlib.sha256(raw).hexdigest(),
                "rows": raw.count(b"\n") - 1,
                "downloaded_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
            man_path.write_text(json.dumps(manifest, indent=2))
            time.sleep(2)
    print("done")


if __name__ == "__main__":
    main()
