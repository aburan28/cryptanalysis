"""Create-new cold-build and capped-run receipts for the frozen image pilot."""

import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / ".resume/short-endomorphism-pilot"
TARGET = ROOT / ".resume/short-endomorphism-cold-target"
BINARY = TARGET / "release/examples/ecc2k130_short_endomorphism_pilot"
RESULT = OUT / "weight-three.json"
CAP = 4 * 1024**3


def sha256(path):
    if not path.exists():
        return None
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def cap_memory():
    resource.setrlimit(resource.RLIMIT_AS, (CAP, CAP))


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in {"build", "run"}:
        raise SystemExit("usage: ecc2k130_short_endomorphism_runner.py build|run")
    stage = sys.argv[1]
    OUT.mkdir(parents=True, exist_ok=True)
    stdout = OUT / f"{stage}.stdout.txt"
    stderr = OUT / f"{stage}.stderr.txt"
    receipt = OUT / f"{stage}.receipt.json"
    if any(path.exists() for path in (stdout, stderr, receipt)):
        raise FileExistsError(f"{stage} already attempted")
    if stage == "build":
        if TARGET.exists():
            raise FileExistsError("cold target already exists")
        command = [
            "/workspace/.cargo/bin/cargo", "+1.88.0", "build", "--release",
            "--example", "ecc2k130_short_endomorphism_pilot", "--manifest-path",
            str(ROOT / "suite/Cargo.toml"),
        ]
        environment = os.environ.copy()
        environment.update(
            RUSTUP_HOME="/workspace/.rustup", CARGO_HOME="/workspace/.cargo",
            CARGO_TARGET_DIR=str(TARGET),
        )
        preexec = None
        wall_cap = None
    else:
        if not BINARY.is_file() or RESULT.exists():
            raise FileNotFoundError("missing binary or prior result")
        command = ["timeout", "120s", str(BINARY), str(RESULT)]
        environment = None
        preexec = cap_memory
        wall_cap = 120
    started = time.monotonic()
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    with stdout.open("xb") as out, stderr.open("xb") as err:
        process = subprocess.run(command, stdout=out, stderr=err, check=False,
                                 env=environment, preexec_fn=preexec)
        out.flush()
        err.flush()
        os.fsync(out.fileno())
        os.fsync(err.fileno())
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    report = {
        "stage": stage, "command": command, "returncode": process.returncode,
        "wall_cap_s": wall_cap, "address_space_cap_bytes": CAP if stage == "run" else None,
        "wall_s": time.monotonic() - started,
        "child_user_s": after.ru_utime - before.ru_utime,
        "child_sys_s": after.ru_stime - before.ru_stime,
        "peak_child_rss_kb": after.ru_maxrss,
        "stdout_sha256": sha256(stdout), "stderr_sha256": sha256(stderr),
        "binary_sha256": sha256(BINARY), "result_sha256": sha256(RESULT),
        "result_bytes": RESULT.stat().st_size if RESULT.exists() else None,
    }
    with receipt.open("x") as sink:
        json.dump(report, sink, indent=2)
        sink.write("\n")
    print(json.dumps(report, indent=2), flush=True)
    raise SystemExit(process.returncode)


if __name__ == "__main__":
    main()
