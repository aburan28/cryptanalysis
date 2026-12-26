"""Create-new build and exact-control receipts for the six-source weight4-dual protocol."""

import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / ".resume/weight4-dual"
TARGET = ROOT / "suite/target-weight4-dual-cold"
CAP = 4 * 1024**3
TEST = "cryptanalysis::cofactor_pullback_six_sat::tests::exact_six_weight_four_dual_unary_fixed_witness_and_wrong_target"
INVALID = "cryptanalysis::cofactor_pullback_six_sat::tests::dual_unary_blocks_invalid_first_and_middle_sources"
GUARDS = "cryptanalysis::cofactor_pullback_six_sat::tests::dual_endpoint_sparse_guards_cover_saturated_and_unsaturated_seeds"
ROOT_CLAUSES = "cryptanalysis::projected_five_union_sat::tests::lazy_first_bridge_guarded_roots_reject_bitwise_mixtures"


def digest(path):
    if path is None or not path.is_file():
        return None
    sha = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1 << 20), b""):
            sha.update(chunk)
    return sha.hexdigest()


def test_binary():
    matches = [path for path in (TARGET / "release/deps").glob("cryptanalysis_suite-*")
               if path.is_file() and os.access(path, os.X_OK)]
    if len(matches) != 1:
        raise FileNotFoundError(f"expected one isolated release libtest binary, found {len(matches)}")
    return matches[0]


def limit_memory():
    resource.setrlimit(resource.RLIMIT_AS, (CAP, CAP))


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in {"build", "rebuild", "control", "invalid", "guards", "root_clauses", "control_final", "invalid_final", "guards_final", "root_clauses_final"}:
        raise SystemExit("usage: ecc2k130_weight4_dual_runner.py build|rebuild|control|invalid|guards|root_clauses|*_final")
    stage = sys.argv[1]
    OUT.mkdir(parents=True, exist_ok=True)
    stdout, stderr, receipt = (OUT / f"{stage}.{suffix}"
                               for suffix in ("stdout", "stderr", "receipt.json"))
    if any(path.exists() for path in (stdout, stderr, receipt)):
        raise FileExistsError(f"{stage} already attempted")
    if stage == "build":
        if TARGET.exists():
            raise FileExistsError("cold target directory already exists")
    if stage in {"build", "rebuild"}:
        command = ["/workspace/.cargo/bin/cargo", "+1.88.0", "test", "--release",
                   "--lib", "--no-run", "--manifest-path", str(ROOT / "suite/Cargo.toml")]
        environment = os.environ.copy()
        environment.update(RUSTUP_HOME="/workspace/.rustup", CARGO_HOME="/workspace/.cargo",
                           CARGO_TARGET_DIR=str(TARGET))
        binary = None
        preexec = None
    else:
        binary = test_binary()
        selected = {"control": TEST, "invalid": INVALID,
                    "guards": GUARDS, "root_clauses": ROOT_CLAUSES,
                    "control_final": TEST, "invalid_final": INVALID,
                    "guards_final": GUARDS, "root_clauses_final": ROOT_CLAUSES}[stage]
        command = ["timeout", "120s", str(binary), "--exact", selected, "--nocapture"]
        environment = None
        preexec = limit_memory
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
    if stage in {"build", "rebuild"} and done.returncode == 0:
        binary = test_binary()
    report = {
        "schema": "ecc2k130.weight4_dual_stage/v1", "stage": stage, "command": command,
        "returncode": done.returncode,
        "wall_cap_s": 120 if stage not in {"build", "rebuild"} else None,
        "address_space_cap_bytes": CAP if stage not in {"build", "rebuild"} else None,
        "wall_s": time.monotonic() - started,
        "child_user_s": after.ru_utime - before.ru_utime,
        "child_sys_s": after.ru_stime - before.ru_stime,
        "peak_child_rss_kb": after.ru_maxrss,
        "stdout_sha256": digest(stdout), "stderr_sha256": digest(stderr),
        "binary_sha256": digest(binary),
    }
    with receipt.open("x") as sink:
        json.dump(report, sink, indent=2)
        sink.write("\n")
    print(json.dumps(report, indent=2), flush=True)
    raise SystemExit(done.returncode)


if __name__ == "__main__":
    main()
