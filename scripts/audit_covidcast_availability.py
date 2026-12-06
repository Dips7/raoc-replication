"""Protocol v3, Phase 0: VALUE-BLIND availability audit for doctor-visits/smoothed_adj_cli (state level).

Requests only fields geo_value,time_value,issue,lag (no value/stderr/sample_size) for every state and
lags 1..14, 21, 28, 42, 56, 90. Writes data/raw/covidcast_audit/availability.csv.gz and prints a summary.
The API key is read from DELPHI_API_KEY (environment only).
"""
from __future__ import annotations

import base64
import gzip
import io
import json
import os
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "raw" / "covidcast_audit"
API = "https://api.delphi.cmu.edu/epidata/covidcast/"
STATES = ["ak", "al", "ar", "az", "ca", "co", "ct", "dc", "de", "fl", "ga", "hi", "ia", "id", "il", "in", "ks",
          "ky", "la", "ma", "md", "me", "mi", "mn", "mo", "ms", "mt", "nc", "nd", "ne", "nh", "nj", "nm", "nv",
          "ny", "oh", "ok", "or", "pa", "ri", "sc", "sd", "tn", "tx", "ut", "va", "vt", "wa", "wi", "wv", "wy"]
LAGS = list(range(1, 15)) + [21, 28, 42, 56, 90]
FIELDS = "geo_value,time_value,issue,lag"          # deliberately no 'value'


def get(url, tries=8):
    key = os.environ.get("DELPHI_API_KEY")
    h = {"User-Agent": "raoc-research-script/0.1"}
    if key:
        h["Authorization"] = "Basic " + base64.b64encode(f"epidata:{key}".encode()).decode()
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=h), timeout=120) as r:
                return json.loads(r.read())
        except Exception as e:  # noqa: BLE001
            print(f"  retry {i + 1}: {e}", flush=True)
            time.sleep(60 if "429" in str(e) else 5 * (i + 1))
    raise RuntimeError(url)


def main():
    assert len(STATES) == 51
    OUT.mkdir(parents=True, exist_ok=True)
    parts = OUT / "_parts"
    parts.mkdir(exist_ok=True)
    for L in LAGS:
        for s in STATES:
            f = parts / f"{s}_lag{L}.json"
            if f.exists():
                continue
            url = (f"{API}?data_source=doctor-visits&signals=smoothed_adj_cli&time_type=day&geo_type=state"
                   f"&geo_values={s}&time_values=20200201-20260917&lag={L}&fields={FIELDS}")
            d = get(url)
            if d.get("result") not in (1, -2):
                sys.exit(f"{s} lag {L}: result {d.get('result')} {d.get('message')}")
            rows = d.get("epidata") or []
            assert all(set(r) <= {"geo_value", "time_value", "issue", "lag"} for r in rows), "unexpected field"
            f.write_text(json.dumps(rows))
            time.sleep(0.3)
        print(f"lag {L} done", flush=True)
    buf = io.StringIO()
    buf.write("geo,day,lag,issue\n")
    for f in sorted(parts.glob("*.json")):
        for r in json.loads(f.read_text()):
            buf.write(f"{r['geo_value']},{r['time_value']},{r['lag']},{r['issue']}\n")
    (OUT / "availability.csv.gz").write_bytes(gzip.compress(buf.getvalue().encode(), mtime=0))
    print("done")


if __name__ == "__main__":
    main()
