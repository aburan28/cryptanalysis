"""Create-new process receipts for the frozen external XOR diagnostic."""

import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / ".resume/external-xor"
PANEL = ROOT / "suite/docs/ic/runs/ecc2k130-two-arm-ordinary-20261225/panel.json"
TEST_BINARY = ROOT / "suite/target/release/deps/cryptanalysis_suite-cf2329839714d407"
EXPORT_BINARY = ROOT / ".resume/external-xor-cold-target/release/examples/ecc2k130_union_xcnf"
PYTHON = ROOT / ".resume/external-xor-venv/bin/python"
XCNF = OUT / "blind-0.xcnf"
META = OUT / "blind-0.meta.json"
MODEL = OUT / "blind-0.model.txt"
REPLAY = OUT / "blind-0.replay.json"
CAP = 4 * 1024**3


def cap_memory():
    resource.setrlimit(resource.RLIMIT_AS, (CAP, CAP))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest() if path.exists() else None


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in {
        "rust_roundtrip", "python_sat", "python_unsat", "export", "solve", "verify"
    }:
        raise SystemExit("usage: ecc2k130_external_xor_runner.py STAGE")
    stage = sys.argv[1]
    OUT.mkdir(parents=True, exist_ok=True)
    outputs = {
        "export": [XCNF, META], "solve": [MODEL], "verify": [REPLAY]
    }.get(stage, [])
    stdout = OUT / f"{stage}.stdout.txt"
    stderr = OUT / f"{stage}.stderr.txt"
    receipt = OUT / f"{stage}.receipt.json"
    if any(path.exists() for path in [stdout, stderr, receipt, *outputs]):
        raise FileExistsError(f"{stage} already attempted; no retry")
    if stage == "rust_roundtrip":
        cmd = [str(TEST_BINARY), "cryptanalysis::sat::tests::extended_dimacs_export_round_trips_xors_and_root_unsat", "--exact", "--nocapture"]
        wall = 120
    elif stage in {"python_sat", "python_unsat"}:
        cmd = [str(PYTHON), str(ROOT / "tools/ecc2k130_external_xor_control.py"), stage[7:]]
        wall = 120
    elif stage == "export":
        cmd = [str(EXPORT_BINARY), "export", str(PANEL), "blind-0", str(XCNF), str(META)]
        wall = 35
    elif stage == "solve":
        cmd = [str(PYTHON), str(ROOT / "suite/examples/ecc2k130_five_s3_pycryptosat.py"),
               str(XCNF), "--solve-seconds", "90", "--model-out", str(MODEL)]
        wall = 120
    else:
        cmd = [str(EXPORT_BINARY), "verify-model", str(PANEL), "blind-0", str(META), str(MODEL), str(REPLAY)]
        wall = 35
    started = time.monotonic()
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    with stdout.open("xb") as so, stderr.open("xb") as se:
        completed = subprocess.run(["timeout", f"{wall}s", *cmd], stdout=so, stderr=se,
                                   check=False, preexec_fn=cap_memory)
        so.flush(); se.flush(); os.fsync(so.fileno()); os.fsync(se.fileno())
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    result = {
        "stage": stage, "command": ["timeout", f"{wall}s", *cmd],
        "returncode": completed.returncode, "wall_cap_s": wall,
        "address_space_cap_bytes": CAP,
        "wall_s": time.monotonic() - started,
        "child_user_s": after.ru_utime - before.ru_utime,
        "child_sys_s": after.ru_stime - before.ru_stime,
        "peak_child_rss_kb": after.ru_maxrss,
        "stdout_sha256": digest(stdout), "stderr_sha256": digest(stderr),
        "panel_sha256": digest(PANEL), "xcnf_sha256": digest(XCNF),
        "metadata_sha256": digest(META), "model_sha256": digest(MODEL),
        "replay_sha256": digest(REPLAY),
    }
    if stage == "rust_roundtrip" and b"1 passed" not in stdout.read_bytes():
        result["control_passed"] = False
    elif stage in {"python_sat", "python_unsat"} and b"passed=true" not in stdout.read_bytes():
        result["control_passed"] = False
    elif stage in {"rust_roundtrip", "python_sat", "python_unsat"}:
        result["control_passed"] = completed.returncode == 0
    with receipt.open("x") as sink:
        json.dump(result, sink, indent=2)
        sink.write("\n")
    print(json.dumps(result, indent=2), flush=True)
    if stage in {"rust_roundtrip", "python_sat", "python_unsat", "export", "verify"}:
        raise SystemExit(completed.returncode or (not result.get("control_passed", True)))


if __name__ == "__main__":
    main()
