"""Process limits and receipts for frozen ECC2K-130 union SAT controls."""

import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / ".resume/union-sat-control"
BINARY = ROOT / "suite/target/release/deps/cryptanalysis_suite-cf2329839714d407"
FILTERS = {
    "verifier": "cryptanalysis::binary_semaev_s6::tests::projected_five_seed_witness_replays_signed_frobenius_row",
    "fixed": "cryptanalysis::projected_five_union_sat::tests::exact_union_five_s3_fixed_witness_replays",
    "mixed": "cryptanalysis::projected_five_union_sat::tests::exact_union_five_s3_mixed_xor_fixed_witness_replays",
    "two_arm": "cryptanalysis::projected_five_union_sat::tests::exact_union_five_s3_two_arm_fixed_witness_replays",
    "two_arm_4g": "cryptanalysis::projected_five_union_sat::tests::exact_union_five_s3_two_arm_fixed_witness_replays",
}


def cap_memory(cap):
    resource.setrlimit(resource.RLIMIT_AS, (cap, cap))


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in FILTERS:
        raise SystemExit("usage: ecc2k130_union_sat_control_runner.py verifier|fixed|mixed|two_arm|two_arm_4g")
    name = sys.argv[1]
    cap = (4 if name == "two_arm_4g" else 2) * 1024**3
    OUT.mkdir(parents=True, exist_ok=True)
    stdout_path = OUT / f"{name}.stdout.txt"
    stderr_path = OUT / f"{name}.stderr.txt"
    receipt_path = OUT / f"{name}.receipt.json"
    if receipt_path.exists():
        raise FileExistsError(receipt_path)
    command = ["timeout", "120s", str(BINARY), FILTERS[name], "--exact", "--nocapture"]
    started = time.monotonic()
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    with stdout_path.open("x", encoding="utf-8") as stdout, stderr_path.open("x", encoding="utf-8") as stderr:
        completed = subprocess.run(command, stdout=stdout, stderr=stderr, check=False, preexec_fn=lambda: cap_memory(cap))
        stdout.flush()
        stderr.flush()
        os.fsync(stdout.fileno())
        os.fsync(stderr.fileno())
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    receipt = {
        "command": command,
        "returncode": completed.returncode,
        "wall_s": time.monotonic() - started,
        "child_user_s": after.ru_utime - before.ru_utime,
        "child_sys_s": after.ru_stime - before.ru_stime,
        "peak_child_rss_kb": after.ru_maxrss,
        "address_space_cap_bytes": cap,
        "wall_cap_s": 120,
    }
    with receipt_path.open("x", encoding="utf-8") as sink:
        json.dump(receipt, sink, indent=2)
        sink.write("\n")
    print(json.dumps(receipt, indent=2), flush=True)
    if completed.returncode != 0:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
