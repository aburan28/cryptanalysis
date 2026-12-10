#!/usr/bin/env python3
"""Select the disclosed original-plus-amendment analysis stream."""
import argparse
import hashlib
import json
from pathlib import Path


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("original", type=Path)
    ap.add_argument("amendment", type=Path)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    original = [json.loads(line) for line in args.original.read_text().splitlines()]
    amended = [json.loads(line) for line in args.amendment.read_text().splitlines()]
    if len(original) != 120 or len(amended) != 30:
        raise SystemExit("expected 120 original and 30 amended rows")
    if any(r["requested_nbits"] != 27 for r in amended):
        raise SystemExit("amendment contains a non-27-bit row")
    selected = [r for r in original if r["requested_nbits"] != 27] + amended
    keys = [(r["requested_nbits"], r["replicate"], r["repetition"], r["arm"]) for r in selected]
    if len(selected) != 120 or len(set(keys)) != 120:
        raise SystemExit("selected stream is not 120 unique cells")
    args.out.write_text("".join(json.dumps(r, separators=(",", ":")) + "\n" for r in selected))
    receipt = {
        "schema": "picard-fold-scaling-selection/v1",
        "original": str(args.original),
        "original_sha256": digest(args.original),
        "original_refusals_27bit": sum(r["requested_nbits"] == 27 and r["exit"] == 1 for r in original),
        "amendment": str(args.amendment),
        "amendment_sha256": digest(args.amendment),
        "selected": str(args.out),
        "selected_sha256": digest(args.out),
        "selected_rows": len(selected),
        "rule": "original 18/21/24-bit rows plus amended 27-bit rows; original 27-bit refusals retained but not selected",
        "pcc": "unverified",
    }
    args.out.with_suffix(".selection.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
