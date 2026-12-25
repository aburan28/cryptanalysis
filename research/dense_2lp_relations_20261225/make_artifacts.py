#!/usr/bin/env python3
"""Bind a dense-2LP run directory to its immutable clyde-frog object prefix."""

import argparse
import datetime
import hashlib
import json
from pathlib import Path


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("run", type=Path)
    parser.add_argument("remote", help="gs:// prefix used for this exact run directory")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    remote = args.remote.rstrip("/")
    files = []
    for path in sorted(p for p in args.run.rglob("*") if p.is_file()):
        relative = path.relative_to(args.run).as_posix()
        files.append({
            "path": relative,
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
            "location": f"{remote}/{relative}",
        })
    manifest = {
        "schema": "dense-2lp-relations-artifacts/v1",
        "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "run": str(args.run),
        "remote": remote,
        "protocol": "research/dense_2lp_relations_20261225/PROTOCOL.md",
        "seeds": "research/dense_2lp_relations_20261225/SEEDS.json",
        "claim_status": "[pcc:unverified]",
        "files": files,
    }
    args.out.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"files": len(files), "bytes": sum(item["bytes"] for item in files), "out": str(args.out)}))


if __name__ == "__main__":
    main()
