"""Create-new receipts for the frozen cyclic-window exact-curve control."""

import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / ".resume/cyclic-window-control"
TARGET = ROOT / ".resume/cyclic-window-cold-target"
BINARY = TARGET / "release/examples/ecc2k130_cyclic_window_control"
RESULT = OUT / "control.json"
BASELINE = OUT / "baseline.json"
CAP = 4 * 1024**3


def digest(path):
    if not path.exists():
        return None
    sha = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1 << 20), b""):
            sha.update(chunk)
    return sha.hexdigest()


def cap_memory():
    resource.setrlimit(resource.RLIMIT_AS, (CAP, CAP))


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in {"build", "rebuild", "baseline_build", "control", "baseline"}:
        raise SystemExit("usage: ecc2k130_cyclic_window_runner.py build|rebuild|baseline_build|control|baseline")
    stage = sys.argv[1]
    OUT.mkdir(parents=True, exist_ok=True)
    stdout = OUT / f"{stage}.stdout.txt"
    stderr = OUT / f"{stage}.stderr.txt"
    receipt = OUT / f"{stage}.receipt.json"
    if any(path.exists() for path in (stdout, stderr, receipt)):
        raise FileExistsError(f"{stage} already attempted")
    if stage in {"build", "rebuild", "baseline_build"}:
        if stage == "build" and TARGET.exists():
            raise FileExistsError("cold target already exists")
        if stage in {"rebuild", "baseline_build"} and not TARGET.exists():
            raise FileNotFoundError("failed cold-build target is missing")
        command = [
            "/workspace/.cargo/bin/cargo", "+1.88.0", "build", "--release",
            "--example", "ecc2k130_cyclic_window_control", "--manifest-path",
            str(ROOT / "suite/Cargo.toml"),
        ]
        environment = os.environ.copy()
        environment.update(RUSTUP_HOME="/workspace/.rustup", CARGO_HOME="/workspace/.cargo",
                           CARGO_TARGET_DIR=str(TARGET))
        preexec = None
    else:
        result_file = RESULT if stage == "control" else BASELINE
        if not BINARY.is_file() or result_file.exists():
            raise FileNotFoundError("missing binary or prior result")
        command = (["timeout", "120s", str(BINARY), str(RESULT)] if stage == "control"
                   else ["timeout", "35s", str(BINARY), "baseline", str(BASELINE)])
        environment = None
        preexec = cap_memory
    start = time.monotonic()
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    with stdout.open("xb") as so, stderr.open("xb") as se:
        done = subprocess.run(command, env=environment, preexec_fn=preexec,
                              stdout=so, stderr=se, check=False)
        so.flush()
        se.flush()
        os.fsync(so.fileno())
        os.fsync(se.fileno())
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    report = {
        "stage": stage, "command": command, "returncode": done.returncode,
        "wall_cap_s": 120 if stage == "control" else 35 if stage == "baseline" else None,
        "address_space_cap_bytes": CAP if stage in {"control", "baseline"} else None,
        "wall_s": time.monotonic() - start,
        "child_user_s": after.ru_utime - before.ru_utime,
        "child_sys_s": after.ru_stime - before.ru_stime,
        "peak_child_rss_kb": after.ru_maxrss,
        "stdout_sha256": digest(stdout), "stderr_sha256": digest(stderr),
        "binary_sha256": digest(BINARY),
        "result_sha256": digest(RESULT if stage != "baseline" else BASELINE),
        "result_bytes": (RESULT if stage != "baseline" else BASELINE).stat().st_size
        if (RESULT if stage != "baseline" else BASELINE).exists() else None,
    }
    with receipt.open("x") as sink:
        json.dump(report, sink, indent=2)
        sink.write("\n")
    print(json.dumps(report, indent=2), flush=True)
    raise SystemExit(done.returncode)


if __name__ == "__main__":
    main()
