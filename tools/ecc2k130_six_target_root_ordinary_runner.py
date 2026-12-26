"""Create-new Rust panel and branch-search receipts for the frozen protocol."""

import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / ".resume/six-target-root"
TARGET = ROOT / "suite/target-six-target-root-cold"
BINARY = TARGET / "release/examples/ecc2k130_six_target_root"
PANEL = ROOT / "suite/docs/ic/runs/ecc2k130-six-target-root-20261225/panel.json"
CAP = 4 * 1024**3


def digest(path):
    if not path.is_file():
        return None
    sha = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1 << 20), b""):
            sha.update(chunk)
    return sha.hexdigest()


def limit_memory():
    resource.setrlimit(resource.RLIMIT_AS, (CAP, CAP))


def main():
    args = sys.argv[1:]
    if args == ["build"]:
        stage = "ordinary-build"
        command = ["/workspace/.cargo/bin/cargo", "+1.88.0", "build", "--release",
                   "--example", "ecc2k130_six_target_root", "--manifest-path",
                   str(ROOT / "suite/Cargo.toml")]
        environment = os.environ.copy()
        environment.update(RUSTUP_HOME="/workspace/.rustup", CARGO_HOME="/workspace/.cargo",
                           CARGO_TARGET_DIR=str(TARGET))
        output = None
        cap = None
        preexec = None
    elif args == ["panel"]:
        stage = "panel"
        if not BINARY.is_file() or PANEL.exists():
            raise FileNotFoundError("missing binary or panel already generated")
        command = ["timeout", "120s", str(BINARY), "panel", str(PANEL)]
        environment = None
        output = PANEL
        cap = 120
        preexec = limit_memory
    elif len(args) == 3 and args[0] == "query" and args[1] in {"blind-0", "blind-1"} and args[2] in {"0", "1", "2", "3"}:
        _, target_id, branch = args
        stage = f"{target_id}-branch-{branch}"
        if not BINARY.is_file() or not PANEL.is_file():
            raise FileNotFoundError("binary or committed panel missing")
        output = OUT / f"{stage}.result.json"
        command = ["timeout", "35s", str(BINARY), "query", str(PANEL),
                   target_id, branch, str(output)]
        environment = None
        cap = 35
        preexec = limit_memory
    else:
        raise SystemExit("usage: ecc2k130_six_target_root_ordinary_runner.py build|panel|query blind-{0,1} {0,1,2,3}")
    OUT.mkdir(parents=True, exist_ok=True)
    stdout, stderr, receipt = (OUT / f"{stage}.{suffix}"
                               for suffix in ("stdout", "stderr", "receipt.json"))
    if any(path.exists() for path in (stdout, stderr, receipt)) or (output is not None and output.exists()):
        raise FileExistsError(f"{stage} already attempted")
    started = time.monotonic()
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    with stdout.open("xb") as out, stderr.open("xb") as err:
        done = subprocess.run(command, env=environment, preexec_fn=preexec,
                              stdout=out, stderr=err, check=False)
        out.flush()
        err.flush()
        os.fsync(out.fileno())
        os.fsync(err.fileno())
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    report = {
        "schema": "ecc2k130.six_target_root_stage/v1", "stage": stage, "command": command,
        "returncode": done.returncode, "wall_cap_s": cap,
        "address_space_cap_bytes": CAP if cap else None,
        "wall_s": time.monotonic() - started,
        "child_user_s": after.ru_utime - before.ru_utime,
        "child_sys_s": after.ru_stime - before.ru_stime,
        "peak_child_rss_kb": after.ru_maxrss,
        "binary_sha256": digest(BINARY), "panel_sha256": digest(PANEL),
        "stdout_sha256": digest(stdout), "stderr_sha256": digest(stderr),
        "result_sha256": digest(output) if output else None,
        "result_bytes": output.stat().st_size if output and output.is_file() else None,
    }
    with receipt.open("x") as sink:
        json.dump(report, sink, indent=2)
        sink.write("\n")
    print(json.dumps(report, indent=2), flush=True)
    raise SystemExit(done.returncode)


if __name__ == "__main__":
    main()
