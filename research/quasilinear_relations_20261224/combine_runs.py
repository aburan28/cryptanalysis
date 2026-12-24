#!/usr/bin/env python3
"""Pair frozen cells across binary-pinned baseline shards and the v2 Semaev run."""

import argparse
import hashlib
import json
from pathlib import Path


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(paths):
    rows = {}
    sources = []
    for path in paths:
        sources.append({"path": str(path), "rows_sha256": sha256(path / "rows.jsonl"), "manifest_sha256": sha256(path / "manifest.json")})
        with (path / "rows.jsonl").open() as handle:
            for line in handle:
                row = json.loads(line)
                cell = row["cell"]
                key = (cell["bits"], cell["seed"], cell["beta"], cell["arm"])
                if key in rows:
                    raise ValueError(f"duplicate cell {key}")
                rows[key] = row
    return rows, sources


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--baseline", type=Path, nargs="+", required=True)
    parser.add_argument("--semaev", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    baseline, baseline_sources = load(args.baseline)
    semaev, semaev_sources = load([args.semaev])
    selected = {}
    for key, row in baseline.items():
        if key[3] in ("pair", "multipoint", "partial"):
            selected[key] = row
    for key, row in semaev.items():
        if key[3] == "semaev":
            selected[key] = row
    expected = set()
    for bits in (16, 20, 24, 28):
        betas = [1 / 3, 0.4] + ([0.25, 0.45] if bits == 24 else [])
        for seed in (11, 23, 37, 53, 71):
            for beta in betas:
                for arm in ("pair", "multipoint", "partial", "semaev"):
                    expected.add((bits, seed, beta, arm))
    missing = sorted(expected - selected.keys())
    extra = sorted(selected.keys() - expected)
    document = {
        "schema": "quasilinear-relations-combined/v1",
        "complete_cells": len(selected),
        "expected_cells": len(expected),
        "missing": missing,
        "extra": extra,
        "baseline_sources": baseline_sources,
        "semaev_sources": semaev_sources,
        "rule": "A0/A1/A2 from v1 baseline; A3 from v2; identical bits/seed/beta; no within-arm version mixing",
    }
    if missing or extra:
        raise SystemExit(json.dumps(document, indent=2))
    args.out.mkdir(parents=True, exist_ok=False)
    with (args.out / "rows.jsonl").open("w") as handle:
        for key in sorted(selected):
            handle.write(json.dumps(selected[key], sort_keys=True) + "\n")
    (args.out / "manifest.json").write_text(json.dumps(document, indent=2, sort_keys=True) + "\n")
    print(f"combined {len(selected)} frozen cells into {args.out}")


if __name__ == "__main__":
    main()
