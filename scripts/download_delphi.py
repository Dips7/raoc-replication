"""Download Delphi FluView wILI records by lag (protocol v2 §2).

For each region in nat, hhs1..hhs10 and each lag 0..26, fetches region, epiweek, issue, lag and
wili for epiweeks 2009-01..2025-52. Writes data/raw/delphi/fluview_<region>.json.gz and
manifest.json with SHA-256. Existing files are never overwritten.
"""
from __future__ import annotations

import base64
import gzip
import os
import hashlib
import json
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "raw" / "delphi"
API = "https://api.delphi.cmu.edu/epidata/fluview/"
REGIONS = ["nat"] + [f"hhs{i}" for i in range(1, 11)]
LAGS = range(0, 27)


PAUSE = 2 if os.environ.get("DELPHI_API_KEY") else 65   # seconds between live requests (anonymous limit: 60/hour)
GROUP = 4       # regions per request (stays below the API row limit)


def get(url, tries=12):
    headers = {"User-Agent": "raoc-research-script/0.1"}
    key = os.environ.get("DELPHI_API_KEY")   # optional; never stored in the repo or the manifest
    if key:
        headers["Authorization"] = "Basic " + base64.b64encode(f"epidata:{key}".encode()).decode()
    req = urllib.request.Request(url, headers=headers)
    for i in range(tries):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.loads(r.read())
        except Exception as e:  # noqa: BLE001
            wait = 300 if "429" in str(e) else 10 * (i + 1)
            print(f"  attempt {i + 1} failed: {e}; waiting {wait}s", flush=True)
            time.sleep(wait)
    raise RuntimeError(url)


def get_cached(regs, L, parts):
    f = parts / f"{'_'.join(regs)}_lag{L}.json"
    if f.exists():
        return json.loads(f.read_text())
    url = f"{API}?regions={','.join(regs)}&epiweeks=200901-202552&lag={L}&fields=region,epiweek,issue,lag,wili"
    d = get(url)
    if d.get("result") not in (1, -2):   # 1 = ok, -2 = no results; 2 would mean truncated
        sys.exit(f"{regs} lag {L}: {d.get('result')} {d.get('message')}")
    f.write_text(json.dumps(d))
    time.sleep(PAUSE)
    return d


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    mp = OUT / "manifest.json"
    man = json.loads(mp.read_text()) if mp.exists() else {"source": API, "files": {}}
    parts = OUT / "_parts"
    parts.mkdir(exist_ok=True)
    todo = [r for r in REGIONS if not (OUT / f"fluview_{r}.json.gz").exists()]
    for gi in range(0, len(todo), GROUP):
        regs = todo[gi:gi + GROUP]
        rows = []
        for L in LAGS:
            rows += get_cached(regs, L, parts).get("epidata") or []
            print(f"{regs} lag {L} ok", flush=True)
        for reg in regs:
            rr = [r for r in rows if r["region"] == reg]
            fn = OUT / f"fluview_{reg}.json.gz"
            data = json.dumps(sorted(rr, key=lambda r: (r["epiweek"], r["lag"])), sort_keys=True).encode()
            fn.write_bytes(gzip.compress(data, mtime=0))
            man["files"][fn.name] = {"rows": len(rr), "sha256_uncompressed": hashlib.sha256(data).hexdigest(),
                                     "query": f"{API}?regions={','.join(regs)}&epiweeks=200901-202552&lag=<0..26>&fields=region,epiweek,issue,lag,wili",
                                     "downloaded_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
            mp.write_text(json.dumps(man, indent=2))
            print(f"{reg}: {len(rr)} rows", flush=True)
    print("done")


if __name__ == "__main__":
    main()
