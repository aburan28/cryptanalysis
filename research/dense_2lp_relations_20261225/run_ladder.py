#!/usr/bin/env python3
"""Frozen orchestration for DENSE-2LP-RELATIONS-20261225; arithmetic stays in Rust."""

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
STUDY = ROOT / "research/dense_2lp_relations_20261225"
BITS = [12, 14, 16, 18]
SEEDS = [11, 23, 37]
ARMS = ["pair", "1lp", "dense2lp"]


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def invoke(command, timeout, log_path):
    started = time.monotonic()
    cpu_started = os.times()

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
    outcome["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    log_path.write_text(json.dumps(outcome, indent=2, sort_keys=True))
    return outcome


def hardware_manifest():
    cpuinfo = Path("/proc/cpuinfo").read_text() if Path("/proc/cpuinfo").exists() else ""
    model = next((line.split(":", 1)[1].strip() for line in cpuinfo.splitlines() if line.startswith("model name")), "unknown")
    meminfo = Path("/proc/meminfo")
    memory_kib = None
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
        "memory_technology": "unknown",
        "cgroup_memory_max": cgroup.read_text().strip() if cgroup.exists() else "unknown",
        "isolation_tier": "algorithmic diagnostic; no isolated timing claim",
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary", type=Path, default=ROOT / "suite/target/release/examples/dense_2lp_relations")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--bits", type=int, nargs="+", default=BITS)
    parser.add_argument("--arms", nargs="+", default=ARMS)
    parser.add_argument("--seed", type=int, action="append")
    parser.add_argument("--repeat", action="store_true")
    parser.add_argument("--timeout", type=int, default=120)
    args = parser.parse_args()
    if args.out.exists() and any(args.out.iterdir()):
        raise SystemExit("output directory must be empty; every rerun gets a new path")
    subprocess.run(["scripts/checkpoint.sh", "gate"], cwd=ROOT, check=True)
    args.out.mkdir(parents=True, exist_ok=True)
    rows_path = args.out / "rows.jsonl"
    manifest = {
        "schema": "dense-2lp-relations-run/v1",
        "study": "DENSE-2LP-RELATIONS-20261225",
        "git_head": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "binary": str(args.binary),
        "binary_sha256": sha256(args.binary),
        "protocol_sha256": sha256(STUDY / "PROTOCOL.md"),
        "seeds_sha256": sha256(STUDY / "SEEDS.json"),
        "repeatability": bool(args.repeat),
        **hardware_manifest(),
        "started_unix": time.time(),
    }
    (args.out / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True))
    selected_seeds = args.seed or SEEDS
    for bits in args.bits:
        for seed in selected_seeds:
            for arm in args.arms:
                tag = f"b{bits}-s{seed}-{arm}"
                replay = args.out / f"{tag}.replay.json"
                command = [str(args.binary), "cell", str(bits), str(seed), arm, str(replay)]
                outcome = invoke(command, args.timeout, args.out / f"{tag}.log")
                if sha256(args.binary) != manifest["binary_sha256"]:
                    raise SystemExit("binary changed during run; preserve as mixed and do not fit")
                reports = [outcome]
                if args.repeat:
                    repeat_replay = args.out / f"{tag}.repeat.replay.json"
                    repeat_command = [str(args.binary), "cell", str(bits), str(seed), arm, str(repeat_replay)]
                    reports.append(invoke(repeat_command, args.timeout, args.out / f"{tag}.repeat.log"))
                row = {"cell": {"bits": bits, "seed": seed, "arm": arm}, "runs": []}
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
                        entry["report"] = json.loads(current["stdout"])
                    except (json.JSONDecodeError, TypeError):
                        entry["report"] = None
                        entry["stdout"] = current["stdout"]
                    row["runs"].append(entry)
                if len(reports) == 2 and all(item["report"] is not None for item in row["runs"]):
                    first = json.dumps(row["runs"][0]["report"], sort_keys=True, separators=(",", ":"))
                    second = json.dumps(row["runs"][1]["report"], sort_keys=True, separators=(",", ":"))
                    row["mathematical_json_equal"] = first == second
                    row["replay_json_equal"] = replay.read_bytes() == (args.out / f"{tag}.repeat.replay.json").read_bytes()
                with rows_path.open("a") as handle:
                    handle.write(json.dumps(row, sort_keys=True) + "\n")
                report = row["runs"][0]["report"]
                if report is None:
                    print(f"{tag}: no report exit={row['runs'][0]['exit_code']} timeout={row['runs'][0]['timed_out']}", flush=True)
                else:
                    print(
                        f"{tag}: rank={report['rank']}/{report['b'] + 1} complete={report['complete']} "
                        f"work={report['complete_work']} edges={report['accepted_edges']}",
                        flush=True,
                    )
    manifest["finished_unix"] = time.time()
    (args.out / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
