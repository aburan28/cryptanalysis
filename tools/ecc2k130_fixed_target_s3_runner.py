"""Frozen process limits and receipts for exact fixed-target S3 controls."""

import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / ".resume/fixed-target-s3"
CAP = 4 * 1024**3
FILTERS = {
    "original_size": "cryptanalysis::projected_five_sat::tests::exact_five_s3_circuit_constructs_for_public_target",
    "original_fixed": "cryptanalysis::projected_five_sat::tests::exact_five_s3_fixed_witness_replays",
    "two_arm_fixed": "cryptanalysis::projected_five_union_sat::tests::exact_union_five_s3_two_arm_fixed_witness_replays",
}


def cap_memory():
    resource.setrlimit(resource.RLIMIT_AS, (CAP, CAP))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    if len(sys.argv) != 3 or sys.argv[1] not in FILTERS:
        raise SystemExit("usage: ecc2k130_fixed_target_s3_runner.py original_size|original_fixed|two_arm_fixed TEST_BINARY")
    name, binary = sys.argv[1], Path(sys.argv[2]).resolve()
    if not binary.is_file():
        raise FileNotFoundError(binary)
    OUT.mkdir(parents=True, exist_ok=True)
    paths = {suffix: OUT / f"{name}.{suffix}" for suffix in ("stdout.txt", "stderr.txt", "receipt.json")}
    if any(path.exists() for path in paths.values()):
        raise FileExistsError("control attempt already exists")
    command = ["timeout", "120s", str(binary), FILTERS[name], "--exact", "--nocapture"]
    started = time.monotonic()
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    with paths["stdout.txt"].open("x") as stdout, paths["stderr.txt"].open("x") as stderr:
        proc = subprocess.run(command, stdout=stdout, stderr=stderr, preexec_fn=cap_memory, check=False)
        stdout.flush()
        stderr.flush()
        os.fsync(stdout.fileno())
        os.fsync(stderr.fileno())
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    receipt = {
        "command": command,
        "binary_sha256": digest(binary),
        "returncode": proc.returncode,
        "wall_s": time.monotonic() - started,
        "child_user_s": after.ru_utime - before.ru_utime,
        "child_sys_s": after.ru_stime - before.ru_stime,
        "peak_child_rss_kb": after.ru_maxrss,
        "wall_cap_s": 120,
        "address_space_cap_bytes": CAP,
        "stdout_sha256": digest(paths["stdout.txt"]),
        "stderr_sha256": digest(paths["stderr.txt"]),
    }
    with paths["receipt.json"].open("x") as sink:
        json.dump(receipt, sink, indent=2)
        sink.write("\n")
    print(json.dumps(receipt, indent=2), flush=True)
    if proc.returncode != 0:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
