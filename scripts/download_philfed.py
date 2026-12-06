"""Download the Philadelphia Fed files for the Kuang (2026, arXiv:2607.05882v2) SPF replication check (protocol v1 section 5).

SPF: median and mean forecasts (growth and level files). RTDSM real-time vintages for the five SPF targets:
  RGDP    routputMvQd.xlsx   monthly vintages of quarterly real output
  EMP     employMvMd.xlsx    monthly vintages of monthly nonfarm payroll employment
  INDPROD iptMvMd.xlsx       monthly vintages of monthly industrial production (total)
  CPI     cpiQvMd.xlsx       quarterly vintages of monthly CPI
  PCE     pconQvQd.xlsx      quarterly vintages of the quarterly PCE price index
Writes data/raw/philfed/<file> + manifest.json (URL, bytes, SHA-256). Never overwrites an existing file.
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "raw" / "philfed"
BASE = "https://www.philadelphiafed.org/-/media/FRBP/Assets/Surveys-And-Data/"
FILES = {
    "medianGrowth.xlsx": "survey-of-professional-forecasters/historical-data/medianGrowth.xlsx",
    "medianLevel.xlsx": "survey-of-professional-forecasters/historical-data/medianLevel.xlsx",
    "meanGrowth.xlsx": "survey-of-professional-forecasters/historical-data/meanGrowth.xlsx",
    "meanLevel.xlsx": "survey-of-professional-forecasters/historical-data/meanLevel.xlsx",
    "routputMvQd.xlsx": "real-time-data/data-files/xlsx/routputMvQd.xlsx",
    "employMvMd.xlsx": "real-time-data/data-files/xlsx/employMvMd.xlsx",
    "iptMvMd.xlsx": "real-time-data/data-files/xlsx/iptMvMd.xlsx",
    "cpiQvMd.xlsx": "real-time-data/data-files/xlsx/cpiQvMd.xlsx",
    "pconQvQd.xlsx": "real-time-data/data-files/xlsx/pconQvQd.xlsx",
}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    mp = OUT / "manifest.json"
    man = json.loads(mp.read_text()) if mp.exists() else {"files": {}}
    for name, rel in FILES.items():
        f = OUT / name
        if f.exists():
            print(f"exists: {name}")
            continue
        url = BASE + rel
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (research script)"})
        with urllib.request.urlopen(req, timeout=120) as r:
            data = r.read()
        if data[:2] != b"PK":
            sys.exit(f"{name}: not an xlsx (got {data[:40]!r})")
        f.write_bytes(data)
        man["files"][name] = {"url": url, "bytes": len(data), "sha256": hashlib.sha256(data).hexdigest(),
                              "downloaded_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
        mp.write_text(json.dumps(man, indent=2))
        print(f"{name}: {len(data):,} bytes")
        time.sleep(1)


if __name__ == "__main__":
    main()
