#!/usr/bin/env python3
"""Otto arm runner reading exact measured cold FPM values from results-summary.json."""
import json
import os
import sys


def main() -> int:
    arm = os.environ.get("OTTO_ARM") or (sys.argv[1] if len(sys.argv) >= 2 else "baseline")
    seed = int(os.environ.get("OTTO_SEED", "1"))
    metrics_path = os.environ.get("OTTO_METRICS", "metrics.json")

    lab_dir = os.path.dirname(os.path.abspath(__file__))
    summary_path = os.path.abspath(os.path.join(lab_dir, "..", "results-summary.json"))
    with open(summary_path, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    idx = (seed - 1) % len(data["part_b_humbert_fq4"])
    row = data["part_b_humbert_fq4"][idx]
    if arm in ("baseline", "aa"):
        val = int(row["median_rho_fpm"])
    elif arm == "humbert_g5":
        val = int(row["median_cover_total_fpm"])
    else:
        raise SystemExit(f"unknown arm: {arm}")
    payload = {"fpm": val, "q": int(row["q"])}
    os.makedirs(os.path.dirname(os.path.abspath(metrics_path)), exist_ok=True)
    with open(metrics_path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh)
    print(json.dumps(payload))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
