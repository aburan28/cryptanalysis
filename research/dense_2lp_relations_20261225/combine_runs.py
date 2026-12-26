#!/usr/bin/env python3
"""Combine frozen dense-2LP shard indices without mixing binary or protocol versions."""

import argparse
import hashlib
import json
from pathlib import Path


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("shards", type=Path, nargs="+")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists() and any(args.out.iterdir()):
        raise SystemExit("combined output directory must be empty")
    args.out.mkdir(parents=True, exist_ok=True)
    manifests = [json.loads((shard / "manifest.json").read_text()) for shard in args.shards]
    pins = {(m["binary_sha256"], m["protocol_sha256"], m["seeds_sha256"], m["git_head"]) for m in manifests}
    if len(pins) != 1:
        raise SystemExit("refusing to mix binary, protocol, seed, or source versions")
    count = 0
    with (args.out / "rows.jsonl").open("w") as output:
        for shard in args.shards:
            with (shard / "rows.jsonl").open() as source:
                for line in source:
                    row = json.loads(line)
                    row["source_shard"] = str(shard)
                    output.write(json.dumps(row, sort_keys=True) + "\n")
                    count += 1
    combined = {
        "schema": "dense-2lp-relations-combined/v1",
        "shards": [str(shard) for shard in args.shards],
        "source_manifests": manifests,
        "rows": count,
        "pin": list(pins)[0],
    }
    (args.out / "manifest.json").write_text(json.dumps(combined, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"rows": count, "rows_sha256": sha256(args.out / "rows.jsonl")}))


if __name__ == "__main__":
    main()
