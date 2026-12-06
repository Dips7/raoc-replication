"""Protocol v3 Study A download: Delphi covidcast doctor-visits/smoothed_adj_cli, 51 states, lags 3..56.

One request per (state, lag) for days 2020-02-01..2026-07-27 (<= ~2,400 rows, under the API row cap;
result 2 = truncated aborts). Each response is cached in data/raw/covidcast/_parts/ (resumable).
Writes doctor-visits_<state>.json.gz + manifest.json (row counts, SHA-256, key-free query).
API key: DELPHI_API_KEY environment variable only. Existing state files are never overwritten.
"""
from __future__ import annotations

import base64
import gzip
import hashlib
import json
import os
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "raw" / "covidcast"
API = "https://api.delphi.cmu.edu/epidata/covidcast/"
STATES = ["ak", "al", "ar", "az", "ca", "co", "ct", "dc", "de", "fl", "ga", "hi", "ia", "id", "il", "in", "ks",
          "ky", "la", "ma", "md", "me", "mi", "mn", "mo", "ms", "mt", "nc", "nd", "ne", "nh", "nj", "nm", "nv",
          "ny", "oh", "ok", "or", "pa", "ri", "sc", "sd", "tn", "tx", "ut", "va", "vt", "wa", "wi", "wv", "wy"]
LAGS = range(3, 57)
DAYS = "20200201-20260727"
BASE = (f"{API}?data_source=doctor-visits&signals=smoothed_adj_cli&time_type=day&geo_type=state"
        f"&time_values={DAYS}&fields=geo_value,time_value,issue,lag,value")


def get(url, tries=10):
    key = os.environ.get("DELPHI_API_KEY")
    h = {"User-Agent": "raoc-research-script/0.1"}
    if key:
        h["Authorization"] = "Basic " + base64.b64encode(f"epidata:{key}".encode()).decode()
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=h), timeout=120) as r:
                return json.loads(r.read())
        except Exception as e:  # noqa: BLE001
            wait = 300 if "429" in str(e) else min(30 * (i + 1), 300)
            print(f"  attempt {i + 1} failed: {e}; waiting {wait}s", flush=True)
            time.sleep(wait)
    raise RuntimeError(url)


def main():
    assert len(STATES) == 51
    OUT.mkdir(parents=True, exist_ok=True)
    parts = OUT / "_parts"
    parts.mkdir(exist_ok=True)
    mp = OUT / "manifest.json"
    man = json.loads(mp.read_text()) if mp.exists() else {"source": API, "query": BASE + "&geo_values=<state>&lag=<3..56>",
                                                          "files": {}}
    for s in STATES:
        fn = OUT / f"doctor-visits_{s}.json.gz"
        if fn.exists():
            continue
        rows = []
        for L in LAGS:
            f = parts / f"{s}_lag{L}.json"
            if f.exists():
                d = json.loads(f.read_text())
            else:
                d = get(f"{BASE}&geo_values={s}&lag={L}")
                if d.get("result") not in (1, -2):
                    sys.exit(f"{s} lag {L}: result {d.get('result')} {d.get('message')}")
                f.write_text(json.dumps(d))
                time.sleep(0.3 if os.environ.get("DELPHI_API_KEY") else 65)
            rows += d.get("epidata") or []
        data = json.dumps(sorted(rows, key=lambda r: (r["time_value"], r["lag"])), sort_keys=True).encode()
        fn.write_bytes(gzip.compress(data, mtime=0))
        man["files"][fn.name] = {"rows": len(rows), "sha256_uncompressed": hashlib.sha256(data).hexdigest(),
                                 "downloaded_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
        mp.write_text(json.dumps(man, indent=2))
        print(f"{s}: {len(rows)} rows", flush=True)
    print("done")


if __name__ == "__main__":
    main()
