"""Process-control-only wrapper for the frozen native adjacent-union census."""

import json
import os
from pathlib import Path
import resource
import subprocess
import time


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / ".resume" / "adjacent-union"


def cap_memory():
    cap = 2 * 1024**3
    resource.setrlimit(resource.RLIMIT_AS, (cap, cap))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    output = OUT / "result.json"
    if output.exists():
        raise FileExistsError(output)
    stdout_path = OUT / "attempt-02.stdout.txt"
    stderr_path = OUT / "attempt-02.stderr.txt"
    receipt_path = OUT / "attempt-02.receipt.json"
    command = [
        "timeout", "1200s",
        str(ROOT / "suite/target/release/examples/ecc2k130_adjacent_union_census"),
        str(ROOT / ".resume/weight5-census"), str(output),
    ]
    started = time.monotonic()
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    with stdout_path.open("x", encoding="utf-8") as stdout, stderr_path.open("x", encoding="utf-8") as stderr:
        completed = subprocess.run(command, stdout=stdout, stderr=stderr, check=False, preexec_fn=cap_memory)
        stdout.flush()
        stderr.flush()
        os.fsync(stdout.fileno())
        os.fsync(stderr.fileno())
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    receipt = {
        "command": command,
        "returncode": completed.returncode,
        "result_exists": output.exists(),
        "wall_s": time.monotonic() - started,
        "child_user_s": after.ru_utime - before.ru_utime,
        "child_sys_s": after.ru_stime - before.ru_stime,
        "peak_child_rss_kb": after.ru_maxrss,
        "address_space_cap_bytes": 2 * 1024**3,
        "wall_cap_s": 1200,
    }
    with receipt_path.open("x", encoding="utf-8") as sink:
        json.dump(receipt, sink, indent=2)
        sink.write("\n")
    print(json.dumps(receipt, indent=2), flush=True)
    if completed.returncode != 0 or not output.exists():
        raise SystemExit(1)


if __name__ == "__main__":
    main()
