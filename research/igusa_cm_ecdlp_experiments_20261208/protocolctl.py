#!/usr/bin/env python3
"""Validate and prepare the frozen Igusa/CM experiment matrix.

This tool never substitutes a math backend. `prepare` creates a run record with
inputs, seed streams, and required evidence paths; a backend-required card stays
unrun until its named algorithm and independent checks are implemented.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import re
import shlex
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MANIFEST = Path(__file__).with_name("protocols.json")
REQUIRED = ("id", "proposal_number", "title", "phase", "fixture_id", "requires",
            "backend", "implementation_status", "source_input", "procedure",
            "observe", "falsifier", "claim_boundary", "source_links",
            "required_raw_artifacts", "seed_streams", "stop_before_claim")


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def read_manifest() -> dict:
    return json.loads(MANIFEST.read_text())


def validate(data: dict) -> list[str]:
    errors = []
    if data.get("schema_version") != "igusa-cm-experiments/v1":
        errors.append("unexpected schema version")
    source = data.get("source_catalog", {})
    source_path = ROOT / source.get("path", "")
    if not source_path.is_file() or digest(source_path.read_bytes()) != source.get("sha256"):
        errors.append("catalog source hash differs from frozen manifest")
    items = data.get("experiments", [])
    if len(items) != 43:
        errors.append(f"expected 43 cards, got {len(items)}")
    ids = [x.get("id") for x in items]
    if ids != [f"ICM-{i:02d}" for i in range(1, 44)]:
        errors.append("cards must contain ICM-01 through ICM-43 in order")
    fixtures = data.get("fixtures", {})
    for index, item in enumerate(items, 1):
        missing = [k for k in REQUIRED if k not in item or item[k] in (None, "", []) and k not in ("requires", "seed_streams")]
        if missing:
            errors.append(f"ICM-{index:02d} missing {','.join(missing)}")
        if item.get("proposal_number") != index:
            errors.append(f"ICM-{index:02d} has wrong proposal_number")
        if item.get("fixture_id") not in fixtures:
            errors.append(f"ICM-{index:02d} has undefined fixture")
        for parent in item.get("requires", []):
            if parent not in ids or parent == item.get("id"):
                errors.append(f"ICM-{index:02d} has invalid dependency {parent}")
        if item.get("implementation_status") not in ("backend_required", "existing_test"):
            errors.append(f"ICM-{index:02d} has unknown implementation status")
        if item.get("implementation_status") == "existing_test" and not item.get("existing_test_commands"):
            errors.append(f"ICM-{index:02d} names no existing test")
        if not all(url.startswith("https://") for url in item.get("source_links", [])):
            errors.append(f"ICM-{index:02d} has a non-HTTPS source")
    children = {x["id"]: x.get("requires", []) for x in items if "id" in x}
    visiting, visited = set(), set()
    def visit(node: str) -> None:
        if node in visiting:
            errors.append(f"dependency cycle at {node}")
            return
        if node in visited or node not in children:
            return
        visiting.add(node)
        for parent in children[node]:
            visit(parent)
        visiting.remove(node)
        visited.add(node)
    for node in children:
        visit(node)
    seed = data.get("seed_protocol", {})
    master = seed.get("master_seed_hex", "")
    if not re.fullmatch(r"[0-9a-f]{64}", master):
        errors.append("master seed must be a 256-bit lowercase hex string")
    if len(set(seed.get("replicates", []))) != len(seed.get("replicates", [])):
        errors.append("replicate names repeat")
    return errors


def find(data: dict, identifier: str) -> dict:
    key = identifier.upper()
    if key.isdigit():
        key = f"ICM-{int(key):02d}"
    for item in data["experiments"]:
        if item["id"] == key:
            return item
    raise ValueError(f"unknown experiment {identifier}")


def derive_seed(data: dict, card: dict, replicate: str, stream: str) -> str:
    identity = "|".join((data["study_id"], replicate, card["fixture_id"], card["phase"], stream))
    master = bytes.fromhex(data["seed_protocol"]["master_seed_hex"])
    return digest(identity.encode("utf-8") + master)[:32]


def prepare(data: dict, card: dict, replicate: str, output: Path) -> Path:
    if replicate not in data["seed_protocol"]["replicates"]:
        raise ValueError(f"replicate {replicate} not in frozen panel")
    output.mkdir(parents=True, exist_ok=False)
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    record = {
        "schema_version": "igusa-cm-run/v1", "status": "not_run", "experiment_id": card["id"],
        "replicate": replicate, "source_revision": revision,
        "protocol_sha256": digest(MANIFEST.read_bytes()),
        "catalog_sha256": data["source_catalog"]["sha256"],
        "fixture": data["fixtures"][card["fixture_id"]],
        "fixture_id": card["fixture_id"],
        "seed_streams": {name: derive_seed(data, card, replicate, name) for name in card["seed_streams"]},
        "backend": card["backend"], "implementation_status": card["implementation_status"],
        "required_raw_artifacts": card["required_raw_artifacts"],
        "stop_before_claim": card["stop_before_claim"],
        "observations": None, "failures": None, "costs": None, "independent_replay": None,
    }
    path = output / "run.json"
    path.write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n")
    return path


def run_existing(data: dict, card: dict, replicate: str, output: Path) -> int:
    if card["implementation_status"] != "existing_test":
        raise ValueError(f"{card['id']} needs a math backend before it can run")
    record_path = prepare(data, card, replicate, output)
    results = []
    for index, command in enumerate(card["existing_test_commands"], 1):
        start = time.monotonic()
        result = subprocess.run(shlex.split(command), cwd=ROOT, text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
        elapsed = time.monotonic() - start
        (output / f"command-{index}.stdout").write_text(result.stdout)
        (output / f"command-{index}.stderr").write_text(result.stderr)
        results.append({"command": command, "exit_code": result.returncode,
                        "elapsed_wall_seconds": elapsed,
                        "stdout_sha256": digest(result.stdout.encode()),
                        "stderr_sha256": digest(result.stderr.encode())})
        if result.returncode:
            break
    record = json.loads(record_path.read_text())
    record["status"] = "local_test_passed" if len(results) == len(card["existing_test_commands"]) and all(x["exit_code"] == 0 for x in results) else "local_test_failed"
    record["test_results"] = results
    record["test_environment"] = {
        "platform": platform.platform(),
        "python": sys.version.split()[0],
        "cargo": subprocess.check_output(["cargo", "--version"], text=True).strip(),
        "rustc": subprocess.check_output(["rustc", "--version"], text=True).strip(),
        "CARGO_TARGET_DIR": os.environ.get("CARGO_TARGET_DIR"),
        "CARGO_PROFILE_TEST_DEBUG": os.environ.get("CARGO_PROFILE_TEST_DEBUG"),
    }
    record_path.write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n")
    print(record_path)
    return 0 if record["status"] == "local_test_passed" else 1


def validate_run(data: dict, path: Path) -> list[str]:
    record = json.loads(path.read_text())
    errors = []
    try:
        card = find(data, record["experiment_id"])
    except (KeyError, ValueError) as exc:
        return [str(exc)]
    if record.get("schema_version") != "igusa-cm-run/v1":
        errors.append("invalid run schema")
    if record.get("protocol_sha256") != digest(MANIFEST.read_bytes()):
        errors.append("run uses a different protocol revision")
    if record.get("fixture_id") != card["fixture_id"]:
        errors.append("fixture ID differs from card")
    if record.get("seed_streams") != {name: derive_seed(data, card, record["replicate"], name) for name in card["seed_streams"]}:
        errors.append("seed streams differ from frozen derivation")
    status = record.get("status")
    if status == "completed":
        for name in card["required_raw_artifacts"]:
            if not (path.parent / name).is_file():
                errors.append(f"missing raw artifact {name}")
        for name in ("observations", "failures", "costs", "independent_replay"):
            if record.get(name) is None:
                errors.append(f"missing completed-run field {name}")
    elif status not in ("not_run", "blocked", "censored", "local_test_passed", "local_test_failed"):
        errors.append(f"unknown status {status}")
    if status in ("blocked", "censored") and not record.get("failures"):
        errors.append("blocked/censored run must name the exact reason")
    if status in ("local_test_passed", "local_test_failed"):
        results = record.get("test_results", [])
        if not results:
            errors.append("local test has no command results")
        for index, result in enumerate(results, 1):
            for suffix, key in (("stdout", "stdout_sha256"), ("stderr", "stderr_sha256")):
                file = path.parent / f"command-{index}.{suffix}"
                if not file.is_file() or digest(file.read_bytes()) != result.get(key):
                    errors.append(f"local test output {file.name} missing or changed")
        if status == "local_test_passed" and any(result.get("exit_code") != 0 for result in results):
            errors.append("local_test_passed contains failing command")
    return errors


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    sub.add_parser("validate")
    sub.add_parser("list")
    show = sub.add_parser("show"); show.add_argument("id")
    prep = sub.add_parser("prepare"); prep.add_argument("id"); prep.add_argument("--replicate", default="r0"); prep.add_argument("--out", type=Path, required=True)
    allprep = sub.add_parser("prepare-all"); allprep.add_argument("--replicate", default="r0"); allprep.add_argument("--out", type=Path, required=True)
    run = sub.add_parser("run-existing"); run.add_argument("id"); run.add_argument("--replicate", default="r0"); run.add_argument("--out", type=Path, required=True)
    check = sub.add_parser("validate-run"); check.add_argument("path", type=Path)
    args = parser.parse_args()
    data = read_manifest()
    errors = validate(data)
    if errors:
        for error in errors:
            print("INVALID:", error, file=sys.stderr)
        return 2
    if args.action == "validate":
        print(f"VALID: {len(data['experiments'])} cards, {len(data['fixtures'])} fixtures, source SHA-256 pinned")
    elif args.action == "list":
        for card in data["experiments"]:
            print(f"{card['id']}  {card['phase']:10} {card['implementation_status']:16} {card['title']}")
    elif args.action == "show":
        print(json.dumps(find(data, args.id), indent=2, ensure_ascii=False))
    elif args.action == "prepare":
        path = prepare(data, find(data, args.id), args.replicate, args.out)
        print(path)
    elif args.action == "prepare-all":
        args.out.mkdir(parents=True, exist_ok=False)
        for card in data["experiments"]:
            prepare(data, card, args.replicate, args.out / card["id"])
        print(f"prepared {len(data['experiments'])} unrun records in {args.out}")
    elif args.action == "run-existing":
        return run_existing(data, find(data, args.id), args.replicate, args.out)
    elif args.action == "validate-run":
        run_errors = validate_run(data, args.path)
        for error in run_errors:
            print("INVALID RUN:", error, file=sys.stderr)
        if run_errors:
            return 2
        print(f"VALID RUN RECORD: {args.path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
