#!/usr/bin/env python3
"""Deterministic Otto arm runner reading the pinned exact GF(2) results JSONL."""
import json
import os
import sys
from pathlib import Path


def main():
    arm = sys.argv[1]
    seed = int(os.environ["OTTO_SEED"])
    out_path = Path(os.environ["OTTO_METRICS"])
    lab_dir = Path(__file__).resolve().parent
    records = [json.loads(line) for line in (lab_dir / "results.jsonl").read_text().splitlines() if line.strip()]

    if arm == "chained_s3":
        row = next(r for r in records if r["arm"] == "chained_s3" and r["n"] == 15 and r["degree"] == 6 and r["seed"] == seed)
        metrics = {
            "n_syz": int(row["n_syz"]),
            "rank": int(row["rank"]),
            "trivial_rank": int(row["trivial_rank"]),
            "hilbert_dim": int(row["hilbert_dim"]),
            "soundness_violations": int(row["soundness_violations"]),
        }
    elif arm == "shape_matched_null":
        row = next(r for r in records if r["arm"] == "shape_matched_null" and r["n"] == 15 and r["degree"] == 6 and r["seed"] == seed)
        metrics = {
            "n_syz": int(row["n_syz"]),
            "rank": int(row["rank"]),
            "trivial_rank": int(row["trivial_rank"]),
            "hilbert_dim": int(row["hilbert_dim"]),
            "soundness_violations": int(row["soundness_violations"]),
        }
    elif arm == "aa_replicate":
        row = next(r for r in records if r["arm"] == "aa_a" and r["n"] == 15 and r["degree"] == 6 and r["seed"] == seed)
        metrics = {
            "n_syz": int(row["n_syz"]),
            "rank": int(row["rank"]),
            "trivial_rank": int(row["trivial_rank"]),
            "hilbert_dim": int(row["hilbert_dim"]),
            "soundness_violations": int(row["soundness_violations"]),
        }
    elif arm == "planted_control":
        r0 = next(r for r in records if r["arm"] == "planted_syzygy_d3" and r["degree"] == 3 and r["planted_mult"] == 0 and r["seed"] == seed)
        r3 = next(r for r in records if r["arm"] == "planted_syzygy_d3" and r["degree"] == 3 and r["planted_mult"] == 3 and r["seed"] == seed)
        excess = int(r3["n_syz"]) - int(r0["n_syz"])
        metrics = {
            "n_syz": int(r3["n_syz"]),
            "slope_ppm": int(excess * 1_000_000 // 3),
            "soundness_violations": int(r0["soundness_violations"] + r3["soundness_violations"]),
        }
    else:
        raise ValueError(f"unknown arm: {arm}")

    out_path.write_text(json.dumps(metrics, sort_keys=True) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
