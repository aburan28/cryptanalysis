#!/usr/bin/env python3
"""Create the requested content-addressed artifact manifest without committing raw data."""

import argparse
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
STUDY = ROOT / "research/quasilinear_relations_20261224"


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("run", type=Path)
    parser.add_argument("--fit", type=Path)
    parser.add_argument("--remote-prefix", default="gs://clyde-frog/artifacts/quasilinear-relations-20261224-v3")
    parser.add_argument("--out", type=Path, default=STUDY / "ARTIFACTS-V3.json")
    parser.add_argument("--binary", type=Path, default=ROOT / "suite/target/release/examples/quasilinear_relations")
    args = parser.parse_args()
    run = args.run.resolve()
    files = []
    sources = [
        STUDY / "PROTOCOL.md",
        STUDY / "PROTOCOL-V3.md",
        STUDY / "HISTORY-V3.json",
        STUDY / "ATTEMPT-LOSS-V3.json",
        STUDY / "OUTCOME-V3.json",
        STUDY / "SEEDS.json",
        STUDY / "S3Discriminant.lean",
        STUDY / "run_ladder.py",
        STUDY / "combine_runs.py",
        STUDY / "fit_results.py",
        STUDY / "test_analysis.py",
        STUDY / "S3Discriminant.lean",
        STUDY / "S3-LEAN.txt",
        ROOT / "suite/src/cryptanalysis/quasilinear_relations.rs",
        ROOT / "suite/examples/quasilinear_relations.rs",
    ]
    if args.fit:
        sources.extend([args.fit, args.fit.with_suffix(".md"), args.fit.with_suffix(".svg"), args.fit.with_suffix(".pdf")])
    for path in sources:
        if path.exists():
            files.append((path, "source", path.resolve().relative_to(ROOT).as_posix()))
    for path in sorted(run.rglob("*")):
        if path.is_file() and "__pycache__" not in path.parts:
            files.append((path, "run", path.relative_to(run).as_posix()))
    files.append((args.binary, "binary", str(args.binary.resolve())))
    artifacts = []
    for path, kind, name in files:
        artifacts.append({
            "path": name,
            "kind": kind,
            "bytes": path.stat().st_size,
            "sha256": digest(path),
            "remote_uri": f"{args.remote_prefix}/{run.name}/{name}" if kind == "run" else None,
        })
    document = {
        "schema": "quasilinear-relations-artifacts/v3",
        "study": "QUASILINEAR-RELATIONS-20261224",
        "run": run.name,
        "protocol": "research/quasilinear_relations_20261224/PROTOCOL-V3.md",
        "historical_manifests_preserved": True,
        "hash": "SHA-256",
        "claim_status": "[pcc:unverified]",
        "artifacts": artifacts,
    }
    args.out.write_text(json.dumps(document, indent=2, sort_keys=True) + "\n")
    print(f"wrote {args.out}: {len(artifacts)} files")


if __name__ == "__main__":
    main()
