"""Download IMF WEO edition vintages (Tier 2) from the DBnomics mirror.

imf.org bulk files time out from this machine; DBnomics stores each WEO edition as its own
dataset (IMF/WEO:YYYY-MM). For every edition available, this fetches real GDP growth
(NGDP_RPCH) and CPI inflation (PCPIPCH) for the fixed country list below and writes one
gzip JSON per edition to data/raw/weo/, plus manifest.json with SHA-256 checksums.
Existing files are never overwritten.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "raw" / "weo"
API = "https://api.db.nomics.world/v22"
# Fixed before any value was inspected (protocol Tier 2: Nepal + small or pegged economies).
COUNTRIES = ["NPL", "BTN", "BGD", "LKA", "MDV", "JOR", "BHR", "OMN", "QAT", "KWT",
             "FJI", "MUS", "BRB", "SEN", "CIV"]
SUBJECTS = ["NGDP_RPCH", "PCPIPCH"]


def get(url: str, tries: int = 4) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": "raoc-research-script/0.1"})
    for i in range(tries):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001
            print(f"  attempt {i + 1} failed: {e}", flush=True)
            time.sleep(5 * (i + 1))
    raise RuntimeError(url)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    man_path = OUT / "manifest.json"
    man = json.loads(man_path.read_text()) if man_path.exists() else {"source": API, "files": {}}
    ds = json.loads(get(f"{API}/datasets/IMF?limit=500"))["datasets"]["docs"]
    editions = sorted(d["code"].split(":")[1] for d in ds if d["code"].startswith("WEO:"))
    man["editions_available"] = editions
    dims = json.dumps({"weo-country": COUNTRIES, "weo-subject": SUBJECTS})
    for ed in editions:
        fn = OUT / f"weo_{ed}.json.gz"
        if fn.exists():
            print(f"skip existing {fn.name}")
            continue
        url = (f"{API}/series/IMF/WEO:{ed}?observations=1&limit=1000&dimensions="
               + urllib.parse.quote(dims))
        raw = get(url)
        doc = json.loads(raw)
        docs = doc["series"]["docs"]
        if doc["series"]["num_found"] > len(docs):
            sys.exit(f"{ed}: paging needed ({doc['series']['num_found']} > {len(docs)})")
        slim = [{"code": s["series_code"], "period": s["period"], "value": s["value"]} for s in docs]
        data = json.dumps({"edition": ed, "series": slim}, sort_keys=True).encode()
        fn.write_bytes(gzip.compress(data, mtime=0))
        man["files"][fn.name] = {"url": url, "n_series": len(slim),
                                 "sha256_uncompressed": hashlib.sha256(data).hexdigest(),
                                 "downloaded_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
        man_path.write_text(json.dumps(man, indent=2))
        print(f"{ed}: {len(slim)} series", flush=True)
        time.sleep(1)
    print("done")


if __name__ == "__main__":
    main()
