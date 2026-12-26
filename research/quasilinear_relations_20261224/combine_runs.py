#!/usr/bin/env python3
"""Combine only binary-pinned corrected v3 rows with strict per-arm guards."""

import argparse
import hashlib
import json
from pathlib import Path

ROW_SCHEMA = "quasilinear-relations-row/v3"
RUN_SCHEMA = "quasilinear-relations-run/v3"
WORK_CAP = 2_000_000_000
TRACE = {
    "pair": "s3_generic_sqrt_v1",
    "multipoint": "none_v1",
    "partial": "none_v1",
    "semaev": "s3_on_curve_factored_v2",
}
ALIASES = {
    "pair_incumbent": "pair",
    "multipoint": "multipoint",
    "partial_pool": "partial",
    "semaev_slice": "semaev",
}


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def raw_charged_work(report):
    work = report.get("work")
    if not isinstance(work, dict):
        return None
    total = 0
    for key in ("fp_mul", "fp_sqr", "fp_inv", "scalar_ops", "hash_ops", "bucket_probes", "filter_ops"):
        value = work.get(key)
        if type(value) is not int or value < 0:
            return None
        total += 16 * value if key == "fp_inv" else value
    return total


def nonnegative_int(report, key):
    value = report.get(key)
    return value if type(value) is int and value >= 0 else None


def clean_report(report, manifest):
    replay = report.get("replay") or {}
    required = {
        "schema": ROW_SCHEMA,
        "run_schema": RUN_SCHEMA,
        "status": "complete",
        "complete": True,
        "binary_sha256": manifest["binary_sha256"],
        "protocol_sha256": manifest["protocol_sha256"],
        "seeds_sha256": manifest["seeds_sha256"],
        "la_status": "ok",
        "candidate_generation_defect": False,
        "cap_exceeded": False,
        "failed_replay": 0,
        "correct": True,
        "multipoint_mismatches": 0,
        "identity_control_pass": True,
    }
    if any(report.get(key) != value for key, value in required.items()):
        return False
    total_work = nonnegative_int(report, "total_work")
    collection_work = nonnegative_int(report, "collection_work")
    la_work = nonnegative_int(report, "la_work")
    if total_work is None or collection_work is None or la_work is None:
        return False
    if raw_charged_work(report) != total_work or total_work > manifest["work_cap"]:
        return False
    if collection_work + la_work != total_work:
        return False
    if report.get("rank") != report.get("b", 0) + 1 or report.get("indep_rank") != report.get("rank"):
        return False
    independent_replay = nonnegative_int(report, "independent_replay_work")
    base_reconstruction = nonnegative_int(report, "factor_base_reconstruction_work")
    target_replay = nonnegative_int(report, "final_target_replay_work")
    if independent_replay is None or base_reconstruction is None or target_replay is None:
        return False
    if independent_replay <= 0 or base_reconstruction <= 0 or target_replay <= 0:
        return False
    if collection_work < independent_replay:
        return False
    relation_replay = independent_replay - base_reconstruction - target_replay
    if replay.get("relations", 0) > 0 and relation_replay <= 0:
        return False
    return (
        replay.get("factor_base_reconstructed") is True
        and replay.get("target_replayed") is True
        and replay.get("cap_exceeded") is False
        and replay.get("failed") == 0
        and replay.get("replayed") == replay.get("relations")
    )


def validate_report(raw, report, manifest):
    cell = raw["cell"]
    arm = ALIASES.get(report.get("arm"), report.get("arm"))
    if arm != cell["arm"] or report.get("trace_variant") != TRACE[arm]:
        raise ValueError(f"arm/trace mismatch for {cell}")
    if report.get("schema") != ROW_SCHEMA or report.get("run_schema") != RUN_SCHEMA:
        raise ValueError(f"schema mismatch for {cell}")
    for key in ("bits", "seed", "beta"):
        if report.get(key) != cell[key]:
            raise ValueError(f"cell coordinate mismatch for {cell}: {key}")
    for key in ("binary_sha256", "protocol_sha256", "seeds_sha256"):
        if report.get(key) != manifest[key]:
            raise ValueError(f"custody mismatch for {cell}: {key}")
    if report.get("cap") != manifest["work_cap"] or manifest["work_cap"] != WORK_CAP:
        raise ValueError(f"cap mismatch for {cell}")
    if (report.get("complete") or report.get("status") == "complete") and not clean_report(report, manifest):
        raise ValueError(f"claimed complete row fails clean guards for {cell}")
    if report.get("total_work", 0) > WORK_CAP and report.get("status") != "cap_exceeded":
        raise ValueError(f"over-cap row has wrong status for {cell}")


def load(paths):
    rows = {}
    sources = []
    binary_by_arm = {}
    protocol_hashes = set()
    seed_hashes = set()
    for path in paths:
        manifest = json.loads((path / "manifest.json").read_text())
        if manifest.get("schema") != RUN_SCHEMA or manifest.get("repeatability") is not True:
            raise ValueError(f"not a repeated corrected v3 run: {path}")
        if manifest.get("work_cap") != WORK_CAP:
            raise ValueError(f"wrong work cap: {path}")
        sources.append({
            "path": str(path),
            "rows_sha256": sha256(path / "rows.jsonl"),
            "manifest_sha256": sha256(path / "manifest.json"),
            "binary_sha256": manifest["binary_sha256"],
            "protocol_sha256": manifest["protocol_sha256"],
            "seeds_sha256": manifest["seeds_sha256"],
        })
        protocol_hashes.add(manifest["protocol_sha256"])
        seed_hashes.add(manifest["seeds_sha256"])
        with (path / "rows.jsonl").open() as handle:
            for line in handle:
                raw = json.loads(line)
                cell = raw["cell"]
                key = (cell["bits"], cell["seed"], cell["beta"], cell["arm"])
                if key in rows:
                    raise ValueError(f"duplicate cell {key}")
                if cell["arm"] not in TRACE or len(raw.get("runs", [])) != 2:
                    raise ValueError(f"invalid arm or repeat count for {key}")
                for index, run in enumerate(raw["runs"]):
                    if run.get("repeat_index") != index:
                        raise ValueError(f"repeat index mismatch for {key}")
                    report = run.get("report")
                    if report is None:
                        if not run.get("timed_out") and run.get("exit_code") == 0:
                            raise ValueError(f"missing successful report for {key}")
                        continue
                    validate_report(raw, report, manifest)
                if any((run.get("report") or {}).get("status") == "complete" for run in raw["runs"]):
                    if raw.get("mathematical_json_equal") is not True or raw.get("replay_json_equal") is not True:
                        raise ValueError(f"complete row lacks repeatability for {key}")
                previous = binary_by_arm.setdefault(cell["arm"], manifest["binary_sha256"])
                if previous != manifest["binary_sha256"]:
                    raise ValueError(f"within-arm binary mixing for {cell['arm']}")
                rows[key] = raw
    if len(protocol_hashes) != 1 or len(seed_hashes) != 1:
        raise ValueError("protocol or seed mixing")
    return rows, sources, binary_by_arm


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--baseline", type=Path, nargs="+", required=True)
    parser.add_argument("--semaev", type=Path, nargs="+", required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    baseline, baseline_sources, baseline_binaries = load(args.baseline)
    semaev, semaev_sources, semaev_binaries = load(args.semaev)
    selected = {}
    for key, row in baseline.items():
        if key[3] in ("pair", "multipoint", "partial"):
            selected[key] = row
    for key, row in semaev.items():
        if key[3] == "semaev":
            selected[key] = row
    binaries = {**baseline_binaries, **semaev_binaries}
    if len(set(binaries.values())) != 1:
        raise ValueError("corrected whole-panel arms must use one binary")
    expected = set()
    for bits in (16, 20, 24, 28):
        betas = [1 / 3, 0.4] + ([0.25, 0.45] if bits == 24 else [])
        for seed in (11, 23, 37, 53, 71):
            for beta in betas:
                for arm in TRACE:
                    expected.add((bits, seed, beta, arm))
    missing = sorted(expected - selected.keys())
    extra = sorted(selected.keys() - expected)
    admitted = {arm: 0 for arm in TRACE}
    for key, raw in selected.items():
        if raw.get("mathematical_json_equal") is True and raw.get("replay_json_equal") is True:
            if all(run.get("exit_code") == 0 and not run.get("timed_out") for run in raw["runs"]):
                if all(run.get("report") and run["report"].get("status") == "complete" for run in raw["runs"]):
                    admitted[key[3]] += 1
    document = {
        "schema": "quasilinear-relations-combined/v3",
        "complete_cells": len(selected),
        "expected_cells": len(expected),
        "missing": missing,
        "extra": extra,
        "baseline_sources": baseline_sources,
        "semaev_sources": semaev_sources,
        "binary_by_arm": binaries,
        "work_cap": WORK_CAP,
        "admitted_repeatable_cells": admitted,
        "rule": "corrected v3 only; A0/A1/A2 generic-v1/none-v1 tags from baseline shards; A3 intended factored-v2 tag from Semaev shards; one binary across all arms; repeatability/replay/cap guards",
        "historical_rows_admitted": False,
    }
    if missing or extra:
        raise SystemExit(json.dumps(document, indent=2))
    trace_rows = {}
    for source in dict.fromkeys([*args.baseline, *args.semaev]):
        path = source / "trace_controls.jsonl"
        if not path.exists():
            continue
        with path.open() as handle:
            for line in handle:
                trace = json.loads(line)
                if trace.get("schema") != "quasilinear-relations-trace-ablation/v3":
                    raise ValueError("trace ablation schema mismatch")
                if trace.get("binary_sha256") != next(iter(set(binaries.values()))):
                    raise ValueError("trace ablation binary mismatch")
                if not trace.get("identical_queries_and_results"):
                    raise ValueError("trace ablation control failed")
                key = (trace["bits"], trace["seed"], trace["beta"])
                if key in trace_rows:
                    raise ValueError(f"duplicate trace ablation {key}")
                trace_rows[key] = trace
    args.out.mkdir(parents=True, exist_ok=False)
    with (args.out / "rows.jsonl").open("w") as handle:
        for key in sorted(selected):
            handle.write(json.dumps(selected[key], sort_keys=True) + "\n")
    (args.out / "manifest.json").write_text(json.dumps(document, indent=2, sort_keys=True) + "\n")
    if trace_rows:
        with (args.out / "trace_controls.jsonl").open("w") as handle:
            for key in sorted(trace_rows):
                handle.write(json.dumps(trace_rows[key], sort_keys=True) + "\n")
    print(f"combined {len(selected)} corrected cells into {args.out}; admitted={admitted}; trace_controls={len(trace_rows)}")


if __name__ == "__main__":
    main()
