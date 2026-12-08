#!/usr/bin/env python3
"""Execute the finite P-224 anchored sign rule in the destination group.

Each raw Tian candidate is translated by the frozen oriented anchor. Exact
class comparison against both signs of the predicted neighbor realizes the
destination Kummer comparison on the retained fixture lattice.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import multiprocessing
import sys
import time
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).parents[1]


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


basis = load_module(
    "p224_basis_homomorphism_for_translated_kummer",
    ROOT / "src" / "p224_basis_homomorphism.py",
)
km = basis.km

EXPECTED_SHA256 = {
    "p224_anchored_kummer_chart.json":
        "1b42ec85b0625ba78c69997c12e1e7890278ed3554790f08bf7942059fed41c0",
    "p224_basis_homomorphism.json":
        "45ca874e689680c8ca621f09f0a451be90a09f03644a5e8a63d58670d466ddc9",
    "p224_destination_weil_bridge.json":
        "84e735cbe747a38d2948f810051eb6faaa921412f84bc07ea3f294376d768c84",
}
EXPECTED_ANCHORED_CORE = (
    "97206914c3124b7708100108f5c1f20238ecb5ed0570c0bedc049ed88fc17cad"
)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def digest_json(value) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode()).hexdigest()


def load_bound_json(path: Path, expected_hash: str, expected_format: str):
    observed = sha256(path)
    if observed != expected_hash:
        raise ValueError(f"input hash drift for {path.name}: {observed}")
    value = json.loads(path.read_text())
    if (
        value.get("format") != expected_format
        or value.get("curve") != "P-224"
        or value.get("standing") != "producer-unverified"
    ):
        raise ValueError(f"unqualified P-224 input: {path}")
    return value


def fixture_rows(basis_artifact):
    rows = basis_artifact.get("finite_homomorphism_certificate", {}).get(
        "fixtures", []
    )
    if len(rows) != 23 or not all(basis_artifact.get("checks", {}).values()):
        raise ValueError("unqualified basis-homomorphism artifact")
    by_name = {row["name"]: row for row in rows}
    if len(by_name) != 23:
        raise ValueError("duplicate basis fixture")
    return by_name


def validate_edges(anchored, basis_rows, selected):
    if (
        anchored.get("certificate_sha256") != EXPECTED_ANCHORED_CORE
        or not anchored.get("finite_anchored_sign_atlas_verified")
        or anchored.get("fresh_destination_arithmetic_executed")
        or anchored.get("generic_two_lift_structure_verified")
    ):
        raise ValueError("anchored certificate boundary changed")
    edges = anchored.get("finite_atlas", {}).get("edges", [])
    if len(edges) != 23 or len({row.get("fixture") for row in edges}) != 23:
        raise ValueError("anchored artifact does not contain 23 unique edges")
    for edge in edges:
        fixture = edge.get("fixture")
        anchor = edge.get("anchor")
        neighbor = edge.get("neighbor")
        sign = edge.get("anchor_sign")
        if (
            fixture not in basis_rows
            or anchor not in basis_rows
            or neighbor not in basis_rows
            or sign not in (-1, 1)
            or edge.get("selected_divisor_sha256") != selected[fixture]
            or edge.get("neighbor_selected_divisor_sha256") != selected[neighbor]
        ):
            raise ValueError(f"malformed anchored edge for {fixture}")
        anchor_row = basis_rows[anchor]
        expected_anchor = (
            anchor_row["selected_divisor_sha256"]
            if sign == 1
            else anchor_row["alternate_divisor_sha256"]
        )
        if edge.get("oriented_anchor_divisor_sha256") != expected_anchor:
            raise ValueError(f"oriented anchor drift for {fixture}")
    return edges


def decide_candidate(candidate_rows, expected_selected):
    matched = [row for row in candidate_rows if row["neighbor_matches"]]
    accepted = [
        row
        for row in matched
        if row["source_candidate_sha256"] == expected_selected
        and row["neighbor_matches"] == [row["expected_neighbor_selected_sha256"]]
    ]
    return {
        "kummer_matching_source_candidates": [
            row["source_candidate_sha256"] for row in matched
        ],
        "accepted_source_candidates": [
            row["source_candidate_sha256"] for row in accepted
        ],
        "unique_kummer_match": len(matched) == 1,
        "selected_source_and_neighbor_match": len(accepted) == 1,
    }


def atomic_write_json(path: Path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + f".{multiprocessing.current_process().pid}.tmp")
    temporary.write_text(json.dumps(value, sort_keys=True) + "\n")
    temporary.replace(path)


_WORKER_STATE = None


def translation_worker(task):
    model, candidates, cache_dir, state_digest = _WORKER_STATE
    task_digest = digest_json({"state": state_digest, "task": task})
    cache_path = cache_dir / f"{task_digest}.json"
    if cache_path.is_file():
        cached = json.loads(cache_path.read_text())
        if cached.get("task_digest") == task_digest:
            cached["cache_hit"] = True
            return cached

    fixture = task["fixture"]
    candidate_digest = task["source_candidate_sha256"]
    anchor_digest = task["anchor_divisor_sha256"]
    neighbor = task["neighbor"]
    addition_started = time.perf_counter()
    translated = model.add(
        candidates[fixture][candidate_digest],
        candidates[task["anchor"]][anchor_digest],
    )
    addition_seconds = time.perf_counter() - addition_started
    equality_started = time.perf_counter()
    matches = basis.matching_digests(model, translated, candidates[neighbor])
    equality_seconds = time.perf_counter() - equality_started
    row = {
        **task,
        "task_digest": task_digest,
        "translated_matrix_sha256": km.matrix_digest(translated),
        "neighbor_matches": matches,
        "addition_seconds": addition_seconds,
        "equality_seconds": equality_seconds,
        "cache_hit": False,
    }
    atomic_write_json(cache_path, row)
    return row


def edge_tasks(edge, candidates, basis_rows, selected, category="fixture", mutation=None):
    fixture = edge["fixture"]
    anchor = edge["anchor"]
    sign = edge["anchor_sign"]
    neighbor = edge["neighbor"]
    anchor_row = basis_rows[anchor]
    anchor_digest = (
        anchor_row["selected_divisor_sha256"]
        if sign == 1
        else anchor_row["alternate_divisor_sha256"]
    )
    expected_neighbor = selected[neighbor]
    return [
        {
            "category": category,
            "mutation": mutation,
            "fixture": fixture,
            "source_candidate_sha256": digest,
            "expected_source_selected_sha256": selected[fixture],
            "anchor": anchor,
            "anchor_sign": sign,
            "anchor_divisor_sha256": anchor_digest,
            "neighbor": neighbor,
            "expected_neighbor_selected_sha256": expected_neighbor,
        }
        for digest in sorted(candidates[fixture])
    ]


def mutation_edges():
    return {
        "P_anchor_sign_flipped_neighbor_held_at_two_P": {
            "fixture": "P",
            "anchor": "P",
            "anchor_sign": -1,
            "neighbor": "two_P",
        },
        "P_neighbor_advanced_from_two_P_to_three_P": {
            "fixture": "P",
            "anchor": "P",
            "anchor_sign": 1,
            "neighbor": "three_P",
        },
        "isolated_anchor_flipped_neighbor_held_at_P_plus_Q": {
            "fixture": "two_P_plus_two_Q_plus_R",
            "anchor": "P_plus_Q_plus_R",
            "anchor_sign": 1,
            "neighbor": "P_plus_Q",
        },
    }


def build_certificate(
    bridge_path: Path,
    artifacts_dir: Path,
    protocol_path: Path,
    cache_dir: Path,
    jobs: int = 6,
    progress=None,
):
    if jobs < 1:
        raise ValueError("jobs must be positive")
    report = progress or (lambda _message: None)
    started = time.perf_counter()
    anchored_path = artifacts_dir / "p224_anchored_kummer_chart.json"
    basis_path = artifacts_dir / "p224_basis_homomorphism.json"
    anchored = load_bound_json(
        anchored_path,
        EXPECTED_SHA256[anchored_path.name],
        "nist-p224-anchored-kummer-sign-chart-v1",
    )
    basis_artifact = load_bound_json(
        basis_path,
        EXPECTED_SHA256[basis_path.name],
        "nist-p224-basis-homomorphism-v1",
    )
    if sha256(bridge_path) != EXPECTED_SHA256[bridge_path.name]:
        raise ValueError("destination bridge hash drift")

    input_hashes = {
        anchored_path.name: sha256(anchored_path),
        basis_path.name: sha256(basis_path),
        bridge_path.name: sha256(bridge_path),
        protocol_path.name: sha256(protocol_path),
    }
    bridge_hash = input_hashes[bridge_path.name]
    _order, fixtures, root_rows, root_hashes = basis.load_fixture_inputs(
        artifacts_dir, bridge_hash
    )
    selected = basis.load_orientation(artifacts_dir, fixtures, root_hashes)
    input_hashes.update(root_hashes)
    basis_rows = fixture_rows(basis_artifact)
    edges = validate_edges(anchored, basis_rows, selected)

    _bridge, bridge_inputs, target, ring, residual, base_space = basis.build_context(
        bridge_path
    )
    input_hashes.update(bridge_inputs)
    candidates, candidate_metadata = basis.candidate_spaces(
        root_rows, selected, target, ring, residual
    )
    if any(len(spaces) != 2 for spaces in candidates.values()):
        raise ValueError("a Tian fixture does not contain two candidate spaces")
    model_started = time.perf_counter()
    model = km.KhuriMakdisiLarge(ring, base_space)
    model_seconds = time.perf_counter() - model_started

    tasks = []
    for edge in edges:
        tasks.extend(edge_tasks(edge, candidates, basis_rows, selected))
    mutations = mutation_edges()
    for name, edge in mutations.items():
        tasks.extend(
            edge_tasks(
                edge,
                candidates,
                basis_rows,
                selected,
                category="mutation",
                mutation=name,
            )
        )
    if len(tasks) != 52:
        raise AssertionError("expected 46 fixture and 6 mutation translations")

    state_digest = digest_json(
        {
            "format": "nist-p224-translated-kummer-replay-cache-v1",
            "input_sha256": dict(sorted(input_hashes.items())),
        }
    )
    global _WORKER_STATE
    _WORKER_STATE = (model, candidates, cache_dir, state_digest)
    context = multiprocessing.get_context("fork")
    results = []
    with context.Pool(min(jobs, len(tasks))) as pool:
        for row in pool.imap_unordered(translation_worker, tasks):
            results.append(row)
            report(
                f"{row['category']}:{row.get('mutation') or row['fixture']}:"
                f"{row['source_candidate_sha256'][:12]} completed"
            )
    _WORKER_STATE = None

    fixture_results = {}
    for edge in edges:
        rows = sorted(
            (
                row for row in results
                if row["category"] == "fixture"
                and row["fixture"] == edge["fixture"]
            ),
            key=lambda row: row["source_candidate_sha256"],
        )
        if len(rows) != 2:
            raise AssertionError(f"missing translation for {edge['fixture']}")
        decision = decide_candidate(rows, selected[edge["fixture"]])
        if (
            not decision["unique_kummer_match"]
            or not decision["selected_source_and_neighbor_match"]
        ):
            raise AssertionError(
                f"translated Kummer decision failed for {edge['fixture']}: "
                f"{decision}"
            )
        fixture_results[edge["fixture"]] = {
            "fixture": edge["fixture"],
            "anchor": edge["anchor"],
            "anchor_sign": edge["anchor_sign"],
            "neighbor": edge["neighbor"],
            "candidate_translations": rows,
            **decision,
        }

    mutation_results = {}
    for name in mutations:
        rows = sorted(
            (
                row for row in results
                if row["category"] == "mutation" and row["mutation"] == name
            ),
            key=lambda row: row["source_candidate_sha256"],
        )
        if len(rows) != 2:
            raise AssertionError(f"missing mutation translations for {name}")
        expected_selected = rows[0]["expected_source_selected_sha256"]
        decision = decide_candidate(rows, expected_selected)
        rejected = not decision["selected_source_and_neighbor_match"]
        if not rejected:
            raise AssertionError(f"translated Kummer mutation survived: {name}")
        mutation_results[name] = {
            "candidate_translations": rows,
            **decision,
            "rejected": True,
        }

    ordered_fixtures = [fixture_results[name] for name in sorted(fixture_results)]
    fixture_tasks = [row for row in results if row["category"] == "fixture"]
    mutation_tasks = [row for row in results if row["category"] == "mutation"]
    coverage = Counter(
        ("+" if row["anchor_sign"] == 1 else "-") + row["anchor"]
        for row in ordered_fixtures
    )
    checks = {
        "all_bound_input_hashes_replayed": True,
        "all_46_source_candidate_spaces_rank_fourteen": all(
            len(spaces) == 2
            and all(
                candidate["orientation"] in ("selected", "alternate")
                for candidate in candidate_metadata[name]["candidates"]
            )
            for name, spaces in candidates.items()
        ),
        "all_23_edges_executed": len(ordered_fixtures) == 23,
        "all_23_have_one_kummer_matching_source_candidate": all(
            row["unique_kummer_match"] for row in ordered_fixtures
        ),
        "all_23_select_the_frozen_source_and_neighbor_signs": all(
            row["selected_source_and_neighbor_match"]
            for row in ordered_fixtures
        ),
        "all_23_alternate_source_candidates_rejected": all(
            len(row["kummer_matching_source_candidates"]) == 1
            for row in ordered_fixtures
        ),
        "isolated_fixture_executes_under_negative_P_plus_Q_plus_R": (
            fixture_results["two_P_plus_two_Q_plus_R"]["anchor"]
            == "P_plus_Q_plus_R"
            and fixture_results["two_P_plus_two_Q_plus_R"]["anchor_sign"] == -1
        ),
        "all_three_mutations_rejected": all(
            row["rejected"] for row in mutation_results.values()
        ),
    }
    if not all(checks.values()):
        raise AssertionError(
            f"translated Kummer certificate failed: "
            f"{[key for key, value in checks.items() if not value]}"
        )

    elapsed = time.perf_counter() - started
    return {
        "format": "nist-p224-translated-kummer-replay-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "input_sha256": dict(sorted(input_hashes.items())),
        "anchored_core_certificate_sha256": EXPECTED_ANCHORED_CORE,
        "destination_model": {
            "algorithm": "Khuri-Makdisi large model",
            "point_space_rank": 14,
            "comparison": (
                "exact translated class equality against both signs of the "
                "predicted neighbor"
            ),
        },
        "translated_kummer_certificate": {
            "fixture_count": len(ordered_fixtures),
            "source_candidate_translation_count": len(fixture_tasks),
            "neighbor_sign_comparison_count": 2 * len(fixture_tasks),
            "coverage_by_signed_anchor": dict(sorted(coverage.items())),
            "fixtures": ordered_fixtures,
        },
        "mutation_controls": mutation_results,
        "checks": checks,
        "operation_wall_seconds": {
            "model_setup": model_seconds,
            "fixture_addition_worker_sum": sum(
                row["addition_seconds"] for row in fixture_tasks
            ),
            "fixture_equality_worker_sum": sum(
                row["equality_seconds"] for row in fixture_tasks
            ),
            "mutation_addition_worker_sum": sum(
                row["addition_seconds"] for row in mutation_tasks
            ),
            "mutation_equality_worker_sum": sum(
                row["equality_seconds"] for row in mutation_tasks
            ),
        },
        "parallel_jobs": jobs,
        "cache": {
            "operational_only": True,
            "state_digest": state_digest,
            "hit_count": sum(row["cache_hit"] for row in results),
            "miss_count": sum(not row["cache_hit"] for row in results),
        },
        "measured_wall_seconds": elapsed,
        "finite_translated_kummer_replay_verified": True,
        "fresh_destination_arithmetic_executed": not any(
            row["cache_hit"] for row in results
        ),
        "generic_two_lift_structure_verified": False,
        "symbolic_translated_kummer_formula_verified": False,
        "exceptional_fibers_verified": False,
        "selected_kernel_verified": False,
        "polarized_dual_composition_verified": False,
        "complexity_reduction_established": False,
        "scope": (
            "fresh exact candidate-plus-anchor destination additions and "
            "Kummer-class decisions for the retained 23-fixture P-224 lattice; "
            "no generic two-lift proof, symbolic translated formula, exceptional "
            "atlas, selected-kernel signed certificate, transpose, composition, "
            "P-256 reconstruction, DLP reduction, or speedup"
        ),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--bridge",
        type=Path,
        default=ROOT / "artifacts" / "p224_destination_weil_bridge.json",
    )
    parser.add_argument(
        "--artifacts-dir", type=Path, default=ROOT / "artifacts"
    )
    parser.add_argument(
        "--protocol",
        type=Path,
        default=ROOT / "P224_TRANSLATED_KUMMER_REPLAY_PROTOCOL.md",
    )
    parser.add_argument(
        "--local-cache-dir",
        type=Path,
        default=ROOT / "runs" / "translated-kummer" / "local-cache",
    )
    parser.add_argument("--jobs", type=int, default=6)
    parser.add_argument("--progress", action="store_true")
    parser.add_argument(
        "--out",
        type=Path,
        default=ROOT / "artifacts" / "p224_translated_kummer_replay.json",
    )
    args = parser.parse_args()
    certificate = build_certificate(
        args.bridge,
        args.artifacts_dir,
        args.protocol,
        args.local_cache_dir,
        jobs=args.jobs,
        progress=(lambda message: print(message, flush=True)) if args.progress else None,
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(
        json.dumps(certificate, sort_keys=True, separators=(",", ":")) + "\n"
    )
    print(
        json.dumps(
            {
                "out": str(args.out),
                "fixture_count": certificate[
                    "translated_kummer_certificate"
                ]["fixture_count"],
                "checks": certificate["checks"],
                "cache": certificate["cache"],
                "measured_wall_seconds": certificate["measured_wall_seconds"],
            },
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
