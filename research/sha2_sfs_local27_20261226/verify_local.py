#!/usr/bin/env python3
"""Independently check SAT witnesses with the standalone FIPS SHA-256 code."""

import importlib.util
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "research/sha256-38step-verification-20261130/sha256_reduced.py"
spec = importlib.util.spec_from_file_location("sha256_reduced", SOURCE)
sha = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sha)


def words(hex_string, count):
    raw = bytes.fromhex(hex_string)
    assert len(raw) == 4 * count
    return [int.from_bytes(raw[4 * i:4 * i + 4], "big") for i in range(count)]


def check(result):
    h = words(result["chaining"], 8)
    m1 = words(result["m1"], 16)
    m2 = words(result["m2"], 16)
    support = {i for i in range(16) if m1[i] != m2[i]}
    delta = 0x27F42515
    checks = {
        "distinct": m1 != m2,
        "support_subset": support <= {4, 12, 13},
        "d4": (m2[4] - m1[4]) & 0xFFFFFFFF == delta,
        "d13": (m2[13] - m1[13]) & 0xFFFFFFFF == (-delta) & 0xFFFFFFFF,
        "collide_14": sha.F(h, m1, 14) == sha.F(h, m2, 14),
        "crate_ir": result["ir_at_14"] is True,
        "crate_direct": result["direct_at_14"] is True,
    }
    return {"checks": checks, "support": sorted(support), "passes": all(checks.values())}


def main(path):
    sha.selftest()
    rows = [json.loads(line) for line in Path(path).read_text().splitlines()]
    checked = []
    for row in rows:
        if row["status"] == "Sat":
            result = check(row["result"])
            checked.append({"arm": row["arm"], "replicate": row["replicate"], **result})
    print(json.dumps({"source": str(SOURCE), "sat_rows": checked}, indent=2))
    return 0 if all(row["passes"] for row in checked) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
