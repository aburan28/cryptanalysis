#!/usr/bin/env python3
"""Orient the six new weight-four rational lifts by exact Jacobian addition."""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import multiprocessing
import sys
import time
from pathlib import Path


ROOT = Path(__file__).parents[1]


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


roots = load_module(
    "p224_weight_four_rational_roots",
    ROOT / "src" / "p224_weight_four_rational_roots.py",
)
km = load_module("p224_jacobian_km", ROOT / "src" / "p224_jacobian_km.py")
fixtures = roots.fixtures
prior_roots = roots.base
prior_fixtures = prior_roots.fixtures
additive = roots.additive

_ORIENTATION_WORKER_STATE = None


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def json_digest(value) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode()).hexdigest()


def load_json(path: Path, expected_format: str):
    value = json.loads(path.read_text())
    if value.get("format") != expected_format or value.get("curve") != "P-224":
        raise ValueError(f"unexpected artifact at {path}")
    return value


def prior_root_path(name: str, roots_dir: Path):
    if name in additive.FIXTURE_ORDER:
        return (
            roots_dir / f"p224_additive_root_{additive.FIXTURE_SLUGS[name]}.json",
            "nist-p224-additive-tian-roots-v1",
        )
    if name in prior_roots.FIXTURE_ORDER:
        return (
            roots_dir / f"p224_interpolation_root_{name.lower()}.json",
            "nist-p224-interpolation-tian-roots-v1",
        )
    raise ValueError(f"{name} is not a retained oriented fixture")


def orient_relation_worker(relation):
    if _ORIENTATION_WORKER_STATE is None:
        raise RuntimeError("orientation worker state is not initialized")
    model, retained_spaces, candidates, prior_selected = _ORIENTATION_WORKER_STATE
    left, right, result = relation
    operations = []
    add_started = time.perf_counter()
    summed = model.add(retained_spaces[left], retained_spaces[right])
    addition_seconds = time.perf_counter() - add_started
    operations.append(
        {
            "operation": "add",
            "left": prior_selected[left],
            "right": prior_selected[right],
            "result_matrix_sha256": km.matrix_digest(summed),
            "wall_seconds": addition_seconds,
        }
    )
    compatible = []
    equality_seconds = 0.0
    for digest, candidate in candidates[result].items():
        equal_started = time.perf_counter()
        equal = model.equal(summed, candidate)
        equal_elapsed = time.perf_counter() - equal_started
        equality_seconds += equal_elapsed
        operations.append(
            {
                "operation": "equal",
                "result": result,
                "candidate": digest,
                "wall_seconds": equal_elapsed,
                "matched": equal,
            }
        )
        if equal:
            compatible.append(digest)
    return {
        "left": left,
        "right": right,
        "result": result,
        "compatible": compatible,
        "addition_seconds": addition_seconds,
        "equality_seconds": equality_seconds,
        "operations": operations,
    }


def build_certificate(
    bridge_path: Path,
    additive_path: Path,
    prior_source_path: Path,
    prior_systems_path: Path,
    prior_orientation_path: Path,
    source_path: Path,
    systems_path: Path,
    acquisition_path: Path,
    protocol_path: Path,
    roots_dir: Path,
    jobs: int = 1,
    progress=None,
):
    report = progress or (lambda _message: None)
    started = time.perf_counter()
    bridge_json = load_json(bridge_path, "nist-p224-destination-weil-bridge-v1")
    retained_source = load_json(
        additive_path, "nist-p224-additive-source-fixtures-v1"
    )
    prior_source = load_json(
        prior_source_path, "nist-p224-interpolation-source-fixtures-v1"
    )
    prior_systems = load_json(
        prior_systems_path, "nist-p224-interpolation-tian-systems-v1"
    )
    prior_orientation = load_json(
        prior_orientation_path,
        "nist-p224-interpolation-destination-orientation-v1",
    )
    source = load_json(
        source_path, "nist-p224-weight-four-rational-source-fixtures-v1"
    )
    systems = load_json(
        systems_path, "nist-p224-weight-four-rational-tian-systems-v1"
    )
    acquisition = load_json(
        acquisition_path, "nist-p224-weight-four-rational-root-acquisition-v1"
    )
    if (
        prior_systems.get("source_fixtures_sha256") != sha256(prior_source_path)
        or prior_orientation.get("input_sha256", {}).get(bridge_path.name)
        != sha256(bridge_path)
        or prior_orientation.get("input_sha256", {}).get(additive_path.name)
        != sha256(additive_path)
        or prior_orientation.get("input_sha256", {}).get(
            "p224_interpolation_source_fixtures.json"
        )
        != sha256(prior_source_path)
        or prior_orientation.get("input_sha256", {}).get(
            "p224_interpolation_tian_systems.json"
        )
        != sha256(prior_systems_path)
        or not prior_orientation.get("all_destination_signs_oriented")
        or not all(prior_orientation.get("checks", {}).values())
        or source.get("input_sha256", {}).get(additive_path.name)
        != sha256(additive_path)
        or source.get("input_sha256", {}).get(prior_source_path.name)
        != sha256(prior_source_path)
        or source.get("input_sha256", {}).get(
            "p224_interpolation_destination_orientation.json"
        )
        != sha256(prior_orientation_path)
        or source.get("input_sha256", {}).get(protocol_path.name)
        != sha256(protocol_path)
        or systems.get("bridge_sha256") != sha256(bridge_path)
        or systems.get("additive_fixtures_sha256") != sha256(additive_path)
        or systems.get("source_fixtures_sha256") != sha256(source_path)
        or systems.get("protocol_sha256") != sha256(protocol_path)
        or acquisition.get("input_sha256", {}).get(source_path.name)
        != sha256(source_path)
        or acquisition.get("input_sha256", {}).get(systems_path.name)
        != sha256(systems_path)
        or acquisition.get("input_sha256", {}).get(protocol_path.name)
        != sha256(protocol_path)
        or not acquisition.get("all_systems_solved")
        or not all(acquisition.get("checks", {}).values())
        or not all(source.get("checks", {}).values())
    ):
        raise ValueError("unqualified weight-four rational orientation inputs")
    expected_relations = [
        {
            "left": left,
            "right": right,
            "result": result,
            "selects": [result],
            "acceptance": "exactly one compatible destination sign assignment",
        }
        for left, right, result in fixtures.ORIENTATION_RELATIONS
    ]
    if source.get("orientation_relations") != expected_relations:
        raise ValueError("weight-four rational orientation graph changed")

    _, target, _, _, _, _ = km.bridge.load_p224()
    origin = km.decode_divisor(bridge_json["canonical_origin_divisor"], target.field)
    target.check(origin, 3)
    ring = km.PlaneQuarticRing(target.field, target.quartic)
    conic, residual = km.origin_conic_and_residual(target, origin)
    base_space = km.conic_base_space(ring, conic)

    prior_selected = prior_orientation.get("orientation", {}).get(
        "selected_divisor_sha256", {}
    )
    prior_names = set(prior_source.get("training_names", [])) | set(
        prior_source.get("heldout_names", [])
    )
    if set(prior_selected) != prior_names:
        raise ValueError("retained interpolation orientation is incomplete")

    input_hashes = {
        bridge_path.name: sha256(bridge_path),
        additive_path.name: sha256(additive_path),
        prior_source_path.name: sha256(prior_source_path),
        prior_systems_path.name: sha256(prior_systems_path),
        prior_orientation_path.name: sha256(prior_orientation_path),
        source_path.name: sha256(source_path),
        systems_path.name: sha256(systems_path),
        acquisition_path.name: sha256(acquisition_path),
        protocol_path.name: sha256(protocol_path),
    }
    retained_spaces = {}
    required_inputs = {
        name
        for relation in fixtures.ORIENTATION_RELATIONS
        for name in relation[:2]
    }
    for name in sorted(required_inputs):
        path, expected_format = prior_root_path(name, roots_dir)
        artifact = load_json(path, expected_format)
        if (
            artifact.get("fixture") != name
            or prior_orientation.get("input_sha256", {}).get(path.name)
            != sha256(path)
            or not all(artifact.get("checks", {}).values())
        ):
            raise ValueError(f"unqualified retained roots for {name}")
        input_hashes[path.name] = sha256(path)
        selected_rows = [
            row
            for row in artifact.get("divisor_orbits", [])
            if row.get("divisor_sha256") == prior_selected[name]
        ]
        if len(selected_rows) != 1:
            raise ValueError(f"retained sign for {name} is absent or ambiguous")
        encoded = selected_rows[0].get("representative_divisor")
        if json_digest(encoded) != prior_selected[name]:
            raise ValueError(f"retained divisor digest changed for {name}")
        divisor = km.decode_divisor(encoded, target.field)
        target.check(divisor, 3)
        space = km.divisor_space(ring, divisor, residual)
        if len(space) != 14:
            raise ValueError(f"retained divisor for {name} is not rank 14")
        retained_spaces[name] = space

    acquisition_rows = {
        row["name"]: row for row in acquisition.get("artifacts", [])
    }
    candidates = {}
    candidate_metadata = {}
    for name in roots.FIXTURE_ORDER:
        path = roots_dir / f"p224_weight_four_rational_root_{name.lower()}.json"
        artifact = load_json(
            path, "nist-p224-weight-four-rational-tian-roots-v1"
        )
        acquired = acquisition_rows.get(name, {})
        if (
            artifact.get("fixture") != name
            or artifact.get("systems_sha256") != sha256(systems_path)
            or acquired.get("sha256") != sha256(path)
            or not all(artifact.get("checks", {}).values())
        ):
            raise ValueError(f"unqualified new roots for {name}")
        input_hashes[path.name] = sha256(path)
        rows = artifact.get("divisor_orbits", [])
        if len(rows) != 2:
            raise ValueError(f"{name} does not contain two divisor orbits")
        candidates[name] = {}
        candidate_metadata[name] = []
        for row in rows:
            encoded = row.get("representative_divisor")
            digest = row.get("divisor_sha256")
            indices = row.get("ordered_root_indices")
            if (
                not isinstance(encoded, dict)
                or json_digest(encoded) != digest
                or not isinstance(indices, list)
                or len(indices) != 6
                or len(set(indices)) != 6
            ):
                raise ValueError(f"malformed {name} divisor orbit")
            divisor = km.decode_divisor(encoded, target.field)
            target.check(divisor, 3)
            space = km.divisor_space(ring, divisor, residual)
            if len(space) != 14:
                raise ValueError(f"{name} divisor does not produce a rank-14 space")
            candidates[name][digest] = space
            candidate_metadata[name].append(
                {
                    "divisor_sha256": digest,
                    "matrix_sha256": km.matrix_digest(space),
                    "ordered_root_indices": indices,
                }
            )
        if len(candidates[name]) != 2:
            raise ValueError(f"{name} divisor candidates are not distinct")

    model_started = time.perf_counter()
    model = km.KhuriMakdisiLarge(ring, base_space)
    model_seconds = time.perf_counter() - model_started
    report(f"model initialized in {model_seconds:.6f}s")
    selected = dict(prior_selected)
    operation_rows = []
    relation_rows = []
    addition_seconds = 0.0
    equality_seconds = 0.0
    if jobs < 1:
        raise ValueError("jobs must be positive")
    global _ORIENTATION_WORKER_STATE
    _ORIENTATION_WORKER_STATE = (
        model,
        retained_spaces,
        candidates,
        prior_selected,
    )
    relation_inputs = list(fixtures.ORIENTATION_RELATIONS)
    if jobs == 1:
        relation_results = [
            orient_relation_worker(relation) for relation in relation_inputs
        ]
    else:
        worker_count = min(jobs, len(relation_inputs))
        context = multiprocessing.get_context("fork")
        with context.Pool(worker_count) as pool:
            relation_results = pool.map(orient_relation_worker, relation_inputs)
    _ORIENTATION_WORKER_STATE = None

    for row in relation_results:
        left = row["left"]
        right = row["right"]
        result = row["result"]
        compatible = row["compatible"]
        addition_seconds += row["addition_seconds"]
        equality_seconds += row["equality_seconds"]
        operation_rows.extend(row["operations"])
        report(
            f"computed {left}+{right} in {row['addition_seconds']:.6f}s"
        )
        if len(compatible) != 1:
            raise AssertionError(
                f"{left}+{right} produced {len(compatible)} compatible signs"
            )
        selected[result] = compatible[0]
        relation_rows.append(
            {
                "left": left,
                "right": right,
                "result": result,
                "selects": [result],
                "compatible_result_signs": compatible,
                "unique": True,
            }
        )
        report(f"selected sign for {result}")

    expected_names = prior_names | set(roots.FIXTURE_ORDER)
    if set(selected) != expected_names:
        raise AssertionError("orientation did not select every fixture")
    alternate = {
        name: next(digest for digest in candidates[name] if digest != selected[name])
        for name in roots.FIXTURE_ORDER
    }
    elapsed = time.perf_counter() - started
    return {
        "format": "nist-p224-weight-four-rational-destination-orientation-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "input_sha256": input_hashes,
        "candidate_orbits": {
            name: sorted(rows, key=lambda row: row["divisor_sha256"])
            for name, rows in candidate_metadata.items()
        },
        "orientation": {
            "selected_divisor_sha256": selected,
            "new_alternate_divisor_sha256": alternate,
            "retained_sign_basis": prior_orientation_path.name,
            "new_sign_basis": (
                "unique exact destination equality along six preregistered relations"
            ),
        },
        "relations": relation_rows,
        "checks": {
            "all_six_source_relations_preverified": True,
            "all_twelve_new_divisors_on_destination_quartic": True,
            "all_twelve_new_large_model_spaces_rank_14": True,
            "all_required_retained_signs_replayed": True,
            "every_relation_has_one_compatible_result_sign": True,
            "all_six_new_signs_selected": True,
            "fresh_heldout_signs_selected_without_interpolation": True,
        },
        "operation_wall_seconds": {
            "model_setup": model_seconds,
            "addition_total": addition_seconds,
            "class_equality_total": equality_seconds,
        },
        "parallel_relation_jobs": min(jobs, len(fixtures.ORIENTATION_RELATIONS)),
        "operations": operation_rows,
        "measured_wall_seconds": elapsed,
        "all_destination_signs_oriented": True,
        "weight_four_rational_interpolation_verified": False,
        "global_source_map_verified": False,
        "exceptional_fibers_verified": False,
        "polarized_dual_composition_verified": False,
        "complexity_reduction_established": False,
        "scope": (
            "six new fixture signs selected by exact destination Jacobian addition "
            "before fitting; interpolation, symbolic global identity, exceptional "
            "charts, transpose, pi-dagger*pi=[3], DLP reduction, and speed claims "
            "remain open"
        ),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--bridge",
        type=Path,
        default=ROOT / "artifacts" / "p224_destination_weil_bridge.json",
    )
    parser.add_argument(
        "--additive",
        type=Path,
        default=ROOT / "artifacts" / "p224_additive_source_fixtures.json",
    )
    parser.add_argument(
        "--prior-source",
        type=Path,
        default=ROOT / "artifacts" / "p224_interpolation_source_fixtures.json",
    )
    parser.add_argument(
        "--prior-systems",
        type=Path,
        default=ROOT / "artifacts" / "p224_interpolation_tian_systems.json",
    )
    parser.add_argument(
        "--prior-orientation",
        type=Path,
        default=ROOT
        / "artifacts"
        / "p224_interpolation_destination_orientation.json",
    )
    parser.add_argument(
        "--source",
        type=Path,
        default=ROOT
        / "artifacts"
        / "p224_weight_four_rational_source_fixtures.json",
    )
    parser.add_argument(
        "--systems",
        type=Path,
        default=ROOT / "artifacts" / "p224_weight_four_rational_tian_systems.json",
    )
    parser.add_argument(
        "--acquisition",
        type=Path,
        default=ROOT
        / "artifacts"
        / "p224_weight_four_rational_root_acquisition.json",
    )
    parser.add_argument(
        "--protocol", type=Path, default=ROOT / "WEIGHT_FOUR_RATIONAL_PROTOCOL.md"
    )
    parser.add_argument("--roots-dir", type=Path, default=ROOT / "artifacts")
    parser.add_argument("--out", type=Path)
    parser.add_argument("--jobs", type=int, default=6)
    parser.add_argument("--progress", action="store_true")
    args = parser.parse_args()
    result = build_certificate(
        args.bridge,
        args.additive,
        args.prior_source,
        args.prior_systems,
        args.prior_orientation,
        args.source,
        args.systems,
        args.acquisition,
        args.protocol,
        args.roots_dir,
        args.jobs,
        (
            (lambda message: print(message, file=sys.stderr, flush=True))
            if args.progress
            else None
        ),
    )
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.out:
        args.out.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
