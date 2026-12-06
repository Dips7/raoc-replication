"""Check the pre-registration record.

Every protocol hash recorded at freezing time (docs/protocol*.sha256) or at run time
(artifacts/runs/*/manifest.json) is compared with the SHA-256 of every line-boundary
prefix of the current protocol files. Amendments and deviations were appended to the
protocol files, so an earlier frozen state is verified when its hash equals the hash of a
prefix of the current file. A recorded hash that matches no prefix is reported, not hidden.

Usage: python scripts/verify_protocols.py
"""
import hashlib
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PROTOCOLS = ["docs/protocol.md", "docs/protocol_v2.md", "docs/protocol_v3.md"]
HEX = re.compile(r"\b[0-9a-f]{64}\b")


def prefix_hashes(path):
    b = (ROOT / path).read_bytes()
    cuts = [i + 1 for i, c in enumerate(b) if c == 10] + [len(b)]
    out = {}
    for i in cuts:
        h = hashlib.sha256(b[:i]).hexdigest()
        out.setdefault(h, (i, i == len(b)))
    return out


def recorded():
    rec = []
    for f in sorted((ROOT / "docs").glob("protocol*.sha256")):
        for line in f.read_text().splitlines():
            for h in HEX.findall(line):
                rec.append((h, f"{f.relative_to(ROOT)}: {line.strip()[:90]}"))
    for m in sorted((ROOT / "artifacts/runs").glob("*/manifest.json")):
        d = json.loads(m.read_text())
        for k, v in d.items():
            if "protocol" in k and isinstance(v, str) and HEX.fullmatch(v):
                rec.append((v, f"{m.relative_to(ROOT)}: {k}"))
    return rec


def main():
    tables = {p: prefix_hashes(p) for p in PROTOCOLS}
    n_ok = n_bad = 0
    for h, where in recorded():
        hit = [(p, tables[p][h]) for p in PROTOCOLS if h in tables[p]]
        if hit:
            p, (nbytes, whole) = hit[0]
            state = "whole current file" if whole else f"first {nbytes} bytes"
            print(f"OK       {h[:12]}  {p} ({state})  <- {where}")
            n_ok += 1
        else:
            print(f"NO MATCH {h[:12]}  <- {where}")
            n_bad += 1
    print(f"\n{n_ok} recorded hashes verified as prefixes of the current protocols; {n_bad} not reproducible.")


if __name__ == "__main__":
    main()
