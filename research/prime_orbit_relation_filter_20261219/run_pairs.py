#!/usr/bin/env python3
import argparse
import datetime as dt
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import subprocess
import time

ROOT = Path(__file__).resolve().parent


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def limit_memory():
    resource.setrlimit(resource.RLIMIT_AS, (4 << 30, 4 << 30))


def cells(seeds, aa):
    if aa:
        return [dict(c) for c in seeds["aa_cells"]]
    return [
        {"kind": kind, "bits": bits, "mode": mode, "seed": seed}
        for kind in seeds["curve_kinds"]
        for bits in seeds["field_bits"]
        for mode in seeds["relation_modes"]
        for seed in seeds["instance_seeds"]
    ]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--baseline", required=True)
    p.add_argument("--candidate", required=True)
    p.add_argument("--baseline-rev", required=True)
    p.add_argument("--candidate-rev", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--cpu", required=True)
    p.add_argument("--aa", action="store_true")
    p.add_argument("--seeds", default=str(ROOT / "SEEDS.json"))
    p.add_argument("--amendment")
    p.add_argument("--cycles", type=int, default=3)
    args = p.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    seed_path = Path(args.seeds)
    seeds = json.loads(seed_path.read_text())["experiment-seeds/v1"]
    binaries = {"A": Path(args.baseline), "B": Path(args.candidate)}
    revisions = {"A": args.baseline_rev, "B": args.candidate_rev}
    manifest = {
        "schema": "prime-orbit-relation-filter-panel/v1",
        "started": dt.datetime.now(dt.timezone.utc).isoformat(),
        "aa": args.aa,
        "cycles": args.cycles,
        "schedule": "ABBA",
        "cpu": args.cpu,
        "timeout_s": 120,
        "address_space_gib": 4,
        "protocol_sha256": sha256(ROOT / "PROTOCOL.md"),
        "seeds_path": str(seed_path),
        "seeds_sha256": sha256(seed_path),
        "runner_sha256": sha256(Path(__file__)),
        "analyzer_sha256": sha256(ROOT / "analyze.py"),
        "arms": {
            arm: {
                "path": str(binaries[arm]),
                "sha256": sha256(binaries[arm]),
                "revision": revisions[arm],
            }
            for arm in "AB"
        },
        "host": {
            "platform": platform.platform(),
            "machine": platform.machine(),
            "processor": platform.processor(),
            "python": platform.python_version(),
        },
        "cells": cells(seeds, args.aa),
    }
    if args.amendment:
        amendment = Path(args.amendment)
        manifest["amendment_path"] = str(amendment)
        manifest["amendment_sha256"] = sha256(amendment)
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    failed = 0
    with open(out / "rows.jsonl", "w") as rows:
        for cell_index, cell in enumerate(manifest["cells"]):
            for cycle in range(args.cycles):
                for position, arm in enumerate("ABBA"):
                    mode = "full" if cell["mode"] == "full" else "lp"
                    label = f"cell{cell_index}-cycle{cycle}-{position}-{arm}"
                    cmd = [
                        "taskset",
                        "-c",
                        str(args.cpu),
                        str(binaries[arm]),
                        cell["kind"],
                        str(cell["bits"]),
                        str(cell["seed"]),
                        mode,
                        label,
                    ]
                    start = time.monotonic()
                    record = {
                        "cell_index": cell_index,
                        "cell": cell,
                        "cycle": cycle,
                        "position": position,
                        "arm": arm,
                        "revision": revisions[arm],
                        "command": cmd,
                    }
                    try:
                        run = subprocess.run(
                            cmd,
                            text=True,
                            capture_output=True,
                            timeout=120,
                            preexec_fn=limit_memory,
                            env={**os.environ, "RUST_BACKTRACE": "1"},
                        )
                        record.update(
                            {
                                "outer_wall_s": time.monotonic() - start,
                                "exit_status": run.returncode,
                                "stdout": run.stdout,
                                "stderr": run.stderr,
                            }
                        )
                        if run.stdout.strip():
                            try:
                                record["payload"] = json.loads(run.stdout)
                            except json.JSONDecodeError as exc:
                                record["payload_error"] = str(exc)
                        if run.returncode != 0:
                            failed += 1
                    except subprocess.TimeoutExpired as exc:
                        failed += 1
                        record.update(
                            {
                                "outer_wall_s": time.monotonic() - start,
                                "exit_status": "timeout",
                                "stdout": exc.stdout.decode() if isinstance(exc.stdout, bytes) else exc.stdout,
                                "stderr": exc.stderr.decode() if isinstance(exc.stderr, bytes) else exc.stderr,
                            }
                        )
                    rows.write(json.dumps(record, sort_keys=True) + "\n")
                    rows.flush()
    manifest["finished"] = dt.datetime.now(dt.timezone.utc).isoformat()
    manifest["failed_invocations"] = failed
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    return int(failed != 0)


if __name__ == "__main__":
    raise SystemExit(main())
