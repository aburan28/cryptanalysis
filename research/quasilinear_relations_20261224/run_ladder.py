#!/usr/bin/env python3
"""Frozen orchestration for corrected protocol v3; arithmetic stays in Rust."""

import argparse
import hashlib
import json
import os
import platform
import resource
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
STUDY = ROOT / "research/quasilinear_relations_20261224"
BITS = [16, 20, 24, 28]
SEEDS = [11, 23, 37, 53, 71]
ARMS = ["pair", "multipoint", "partial", "semaev"]
MAIN_BETAS = [1 / 3, 0.4]
EXTRA_BETAS = [0.25, 0.45]
WORK_CAP = 2_000_000_000


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def cells(selected_bits, selected_arms):
    for bits in selected_bits:
        betas = list(MAIN_BETAS)
        if bits == 24:
            betas.extend(EXTRA_BETAS)
        for seed in SEEDS:
            for beta in betas:
                for arm in selected_arms:
                    yield bits, seed, beta, arm


def invoke(command, timeout, log_path):
    started = time.monotonic()
    cpu_started = os.times()
    peak_started = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss

    def limits():
        resource.setrlimit(resource.RLIMIT_CPU, (timeout, timeout + 1))
        resource.setrlimit(resource.RLIMIT_AS, (2 * 1024 ** 3, 2 * 1024 ** 3))

    try:
        result = subprocess.run(
            command,
            cwd=ROOT,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            timeout=timeout,
            check=False,
            preexec_fn=limits,
        )
        outcome = {
            "command": command,
            "exit_code": result.returncode,
            "stdout": result.stdout,
            "stderr": result.stderr,
            "timed_out": False,
        }
    except subprocess.TimeoutExpired as error:
        outcome = {
            "command": command,
            "exit_code": None,
            "stdout": (error.stdout or b"").decode() if isinstance(error.stdout, bytes) else (error.stdout or ""),
            "stderr": (error.stderr or b"").decode() if isinstance(error.stderr, bytes) else (error.stderr or ""),
            "timed_out": True,
        }
    cpu_finished = os.times()
    outcome["wall_s"] = time.monotonic() - started
    outcome["cpu_s"] = (
        cpu_finished.children_user + cpu_finished.children_system
        - cpu_started.children_user - cpu_started.children_system
    )
    outcome["peak_rss_kib"] = max(
        peak_started,
        resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
    )
    log_path.write_text(json.dumps(outcome, indent=2, sort_keys=True))
    return outcome


def hardware_manifest():
    cpuinfo = Path("/proc/cpuinfo").read_text() if Path("/proc/cpuinfo").exists() else ""
    model = next((line.split(":", 1)[1].strip() for line in cpuinfo.splitlines() if line.startswith("model name")), "unknown")
    memory_kib = None
    meminfo = Path("/proc/meminfo")
    if meminfo.exists():
        for line in meminfo.read_text().splitlines():
            if line.startswith("MemTotal:"):
                memory_kib = int(line.split()[1])
                break
    cgroup = Path("/sys/fs/cgroup/memory.max")
    return {
        "python": sys.version,
        "platform": platform.platform(),
        "machine": platform.machine(),
        "processor": platform.processor(),
        "cpu_model": model,
        "cpu_count": os.cpu_count(),
        "allowed_cpus": sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None,
        "memory_kib": memory_kib,
        "cgroup_memory_max": cgroup.read_text().strip() if cgroup.exists() else "unknown",
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary", type=Path, default=ROOT / "suite/target/release/examples/quasilinear_relations")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--bits", type=int, nargs="+", default=BITS)
    parser.add_argument("--arms", nargs="+", default=ARMS)
    parser.add_argument("--seed", type=int, action="append")
    parser.add_argument("--repeat", action="store_true")
    parser.add_argument("--timeout", type=int, default=600)
    parser.add_argument("--protocol", type=Path, default=STUDY / "PROTOCOL-V3.md")
    parser.add_argument("--trace-controls", action="store_true")
    args = parser.parse_args()
    if args.out.exists() and any(args.out.iterdir()):
        raise SystemExit("output directory must be empty; every rerun gets a new path")
    if args.protocol.resolve() != (STUDY / "PROTOCOL-V3.md").resolve():
        raise SystemExit("corrected runs must use PROTOCOL-V3.md")
    args.out.mkdir(parents=True, exist_ok=True)
    rows_path = args.out / "rows.jsonl"
    source_paths = [
        ROOT / "suite/src/cryptanalysis/quasilinear_relations.rs",
        ROOT / "suite/examples/quasilinear_relations.rs",
        STUDY / "run_ladder.py",
    ]
    source_hashes = {str(path.relative_to(ROOT)): sha256(path) for path in source_paths}
    manifest = {
        "schema": "quasilinear-relations-run/v3",
        "study": "QUASILINEAR-RELATIONS-20261224",
        "protocol": str(args.protocol.relative_to(ROOT)),
        "work_cap": WORK_CAP,
        "binary": str(args.binary),
        "binary_sha256": sha256(args.binary),
        "protocol_sha256": sha256(args.protocol),
        "seeds_sha256": sha256(STUDY / "SEEDS.json"),
        "source_sha256": source_hashes,
        "repeatability": bool(args.repeat),
        **hardware_manifest(),
        "started_unix": time.time(),
    }
    (args.out / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True))
    control = invoke([str(args.binary), "controls"], args.timeout, args.out / "controls.log")
    if control["exit_code"] != 0:
        raise SystemExit("controls failed; see controls.log")
    selected_seeds = args.seed or SEEDS
    for bits, seed, beta, arm in cells(args.bits, args.arms):
        if seed not in selected_seeds:
            continue
        tag = f"b{bits}-s{seed}-beta{beta:.8f}-{arm}"
        replay = args.out / f"{tag}.replay.json"
        command = [str(args.binary), "cell", str(bits), str(seed), repr(beta), arm, str(replay)]
        outcome = invoke(command, args.timeout, args.out / f"{tag}.log")
        if sha256(args.binary) != manifest["binary_sha256"]:
            raise SystemExit("binary changed during run; preserve this run as mixed and do not fit it")
        reports = [outcome]
        if args.repeat:
            repeat_replay = args.out / f"{tag}.repeat.replay.json"
            repeat_command = [str(args.binary), "cell", str(bits), str(seed), repr(beta), arm, str(repeat_replay)]
            reports.append(invoke(repeat_command, args.timeout, args.out / f"{tag}.repeat.log"))
        row = {"cell": {"bits": bits, "seed": seed, "beta": beta, "arm": arm}, "runs": []}
        for index, current in enumerate(reports):
            entry = {
                "repeat_index": index,
                "exit_code": current["exit_code"],
                "timed_out": current["timed_out"],
                "wall_s": current["wall_s"],
                "cpu_s": current["cpu_s"],
                "peak_rss_kib": current["peak_rss_kib"],
                "stderr": current["stderr"],
            }
            try:
                report = json.loads(current["stdout"])
                report.update({
                    "run_schema": manifest["schema"],
                    "binary_sha256": manifest["binary_sha256"],
                    "protocol_sha256": manifest["protocol_sha256"],
                    "seeds_sha256": manifest["seeds_sha256"],
                    "source_sha256": source_hashes,
                })
                entry["report"] = report
            except (json.JSONDecodeError, TypeError):
                entry["report"] = None
                entry["stdout"] = current["stdout"]
            row["runs"].append(entry)
        if len(reports) == 2:
            first_report, second_report = (item["report"] for item in row["runs"])
            repeat_replay = args.out / f"{tag}.repeat.replay.json"
            if first_report is not None and second_report is not None:
                first = json.dumps(first_report, sort_keys=True, separators=(",", ":"))
                second = json.dumps(second_report, sort_keys=True, separators=(",", ":"))
                row["mathematical_json_equal"] = first == second
                row["replay_json_equal"] = replay.exists() and repeat_replay.exists() and replay.read_bytes() == repeat_replay.read_bytes()
                row["repeatability_status"] = "compared"
            elif all(item["timed_out"] for item in row["runs"]):
                row["mathematical_json_equal"] = None
                row["replay_json_equal"] = None
                row["repeatability_status"] = "both_censored"
            else:
                row["mathematical_json_equal"] = False
                row["replay_json_equal"] = False
                row["repeatability_status"] = "mismatched_censoring"
        with rows_path.open("a") as handle:
            handle.write(json.dumps(row, sort_keys=True) + "\n")
        report = row["runs"][0]["report"]
        if report is None:
            print(f"{tag}: no report (exit={row['runs'][0]['exit_code']}, timeout={row['runs'][0]['timed_out']})", flush=True)
        else:
            print(
                f"{tag}: status={report.get('status')} rank={report.get('rank')}/{report['b'] + 1} "
                f"work={report.get('total_work')} rho={report.get('ratio_vs_rho')}",
                flush=True,
            )
    if args.trace_controls:
        trace_path = args.out / "trace_controls.jsonl"
        for bits in args.bits:
            betas = list(MAIN_BETAS) + (list(EXTRA_BETAS) if bits == 24 else [])
            for seed in selected_seeds:
                for beta in betas:
                    tag = f"trace-b{bits}-s{seed}-beta{beta:.8f}"
                    command = [str(args.binary), "trace-cell", str(bits), str(seed), repr(beta), "32"]
                    outcome = invoke(command, args.timeout, args.out / f"{tag}.log")
                    if outcome["exit_code"] != 0 or outcome["timed_out"]:
                        raise SystemExit(f"trace control failed: {tag}")
                    trace = json.loads(outcome["stdout"])
                    trace.update({
                        "binary_sha256": manifest["binary_sha256"],
                        "protocol_sha256": manifest["protocol_sha256"],
                        "seeds_sha256": manifest["seeds_sha256"],
                    })
                    if not trace.get("identical_queries_and_results"):
                        raise SystemExit(f"trace control mismatch: {tag}")
                    with trace_path.open("a") as handle:
                        handle.write(json.dumps(trace, sort_keys=True) + "\n")
    manifest["finished_unix"] = time.time()
    (args.out / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
