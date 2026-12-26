#!/usr/bin/env python3
"""Run the frozen SHA-256 local-path SAT panel, recording every trial."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import time

HERE = Path(__file__).resolve().parent
MANIFEST = HERE / "seed_manifest.json"
OUT = HERE / "runs" / "panel.jsonl"
MEMORY_BYTES = 4 * 1024**3
WALL_SECONDS = 180
BUDGET = 1_000_000


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def limit_memory():
    resource.setrlimit(resource.RLIMIT_AS, (MEMORY_BYTES, MEMORY_BYTES))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    binary = args.binary.resolve(strict=True)
    binary_hash = sha256(binary)
    manifest = json.loads(MANIFEST.read_text())
    manifest_hash = sha256(MANIFEST)
    assert manifest_hash == "8367628c5ca3ed4e722cf0784d1dd85fcdba56d77b08161b3bf4076b98ae8477"
    OUT.parent.mkdir(parents=True, exist_ok=True)
    done = {}
    if OUT.exists():
        for line in OUT.read_text().splitlines():
            row = json.loads(line)
            key = (row["arm"], row["replicate"])
            assert key not in done
            assert row["binary_sha256"] == binary_hash and row["seed_manifest_sha256"] == manifest_hash
            done[key] = row
    for arm in "ABC":
        for item in manifest["seeds"]:
            replicate, seed = item["replicate"], item["seed_u64"]
            if (arm, replicate) in done:
                continue
            command = [str(binary), arm, str(seed), str(BUDGET)]
            started = time.time()
            try:
                run = subprocess.run(
                    command,
                    capture_output=True,
                    text=True,
                    timeout=WALL_SECONDS,
                    check=False,
                    preexec_fn=limit_memory,
                )
                if run.returncode == 0:
                    result = json.loads(run.stdout)
                    status = result["status"]
                else:
                    result = None
                    status = "ProcessFailure"
                stderr = run.stderr
                returncode = run.returncode
            except subprocess.TimeoutExpired as e:
                result = None
                status = "Timeout"
                stderr = (e.stderr or b"").decode(errors="replace") if isinstance(e.stderr, bytes) else e.stderr or ""
                returncode = None
            row = {
                "study": manifest["study_id"],
                "arm": arm,
                "replicate": replicate,
                "seed_u64": seed,
                "seed_manifest_sha256": manifest_hash,
                "binary_sha256": binary_hash,
                "command": command,
                "wall_cap_seconds": WALL_SECONDS,
                "memory_cap_bytes": MEMORY_BYTES,
                "elapsed_seconds": time.time() - started,
                "status": status,
                "returncode": returncode,
                "stderr": stderr,
                "result": result,
            }
            with OUT.open("a") as f:
                f.write(json.dumps(row, sort_keys=True) + "\n")
                f.flush()
                os.fsync(f.fileno())
            print(f"{arm} replicate={replicate} seed={seed}: {status}", flush=True)


if __name__ == "__main__":
    main()
