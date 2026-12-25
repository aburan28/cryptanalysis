"""Process-only limits and create-new receipts for the frozen four-target gate."""

import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
PANEL = ROOT / "suite/docs/ic/runs/ecc2k130-two-arm-ordinary-20261225/panel.json"
OUT = ROOT / ".resume/two-arm-ordinary"
BINARY = ROOT / "suite/target/release/examples/ecc2k130_two_arm_ordinary"
CAP = 4 * 1024**3
MODE = "query"


def cap_memory():
    resource.setrlimit(resource.RLIMIT_AS, (CAP, CAP))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest() if path.exists() else None


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in {"blind-0", "blind-1", "blind-2", "blind-3"}:
        raise SystemExit("usage: ecc2k130_two_arm_ordinary_runner.py blind-0|blind-1|blind-2|blind-3")
    target_id = sys.argv[1]
    OUT.mkdir(parents=True, exist_ok=True)
    stdout_path = OUT / f"{target_id}.stdout.txt"
    stderr_path = OUT / f"{target_id}.stderr.txt"
    result_path = OUT / f"{target_id}.result.json"
    receipt_path = OUT / f"{target_id}.receipt.json"
    if any(path.exists() for path in (stdout_path, stderr_path, result_path, receipt_path)):
        raise FileExistsError("attempt already exists; no retry is admitted")
    command = ["timeout", "35s", str(BINARY), MODE, str(PANEL), target_id, str(result_path)]
    started = time.monotonic()
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    with stdout_path.open("x", encoding="utf-8") as stdout, stderr_path.open("x", encoding="utf-8") as stderr:
        completed = subprocess.run(command, stdout=stdout, stderr=stderr, check=False, preexec_fn=cap_memory)
        stdout.flush()
        stderr.flush()
        os.fsync(stdout.fileno())
        os.fsync(stderr.fileno())
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    result = json.loads(result_path.read_text()) if result_path.exists() else None
    status = result["status"] if completed.returncode == 0 and result else (
        "timeout" if completed.returncode == 124 else "failed_or_oom"
    )
    receipt = {
        "target_id": target_id,
        "panel_sha256": digest(PANEL),
        "binary_sha256": digest(BINARY),
        "command": command,
        "status": status,
        "returncode": completed.returncode,
        "wall_s": time.monotonic() - started,
        "child_user_s": after.ru_utime - before.ru_utime,
        "child_sys_s": after.ru_stime - before.ru_stime,
        "peak_child_rss_kb": after.ru_maxrss,
        "address_space_cap_bytes": CAP,
        "wall_cap_s": 35,
        "stdout_sha256": digest(stdout_path),
        "stderr_sha256": digest(stderr_path),
        "result_sha256": digest(result_path),
    }
    with receipt_path.open("x", encoding="utf-8") as sink:
        json.dump(receipt, sink, indent=2)
        sink.write("\n")
    print(json.dumps(receipt, indent=2), flush=True)


if __name__ == "__main__":
    main()
