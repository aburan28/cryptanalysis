#!/usr/bin/env python3
"""Replay the retained P-224 fixture lattice from three destination images.

This is an exact finite homomorphism/sign check in the accepted plane
quartic's Khuri--Makdisi group.  It deliberately does not infer a generic
signed correspondence from the 23 retained fixtures.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import multiprocessing
import sys
import time
from dataclasses import dataclass
from pathlib import Path


ROOT = Path(__file__).parents[1]


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


km = load_module("p224_jacobian_km_for_basis_homomorphism", ROOT / "src" / "p224_jacobian_km.py")


@dataclass(frozen=True)
class Family:
    name: str
    source_file: str
    source_format: str
    root_prefix: str
    root_format: str


FAMILIES = (
    Family(
        "additive",
        "p224_additive_source_fixtures.json",
        "nist-p224-additive-source-fixtures-v1",
        "p224_additive_root_",
        "nist-p224-additive-tian-roots-v1",
    ),
    Family(
        "interpolation",
        "p224_interpolation_source_fixtures.json",
        "nist-p224-interpolation-source-fixtures-v1",
        "p224_interpolation_root_",
        "nist-p224-interpolation-tian-roots-v1",
    ),
    Family(
        "weight_four_rational",
        "p224_weight_four_rational_source_fixtures.json",
        "nist-p224-weight-four-rational-source-fixtures-v1",
        "p224_weight_four_rational_root_",
        "nist-p224-weight-four-rational-tian-roots-v1",
    ),
)

BASIS_NAMES = ("P", "Q", "R")


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def json_digest(value) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode()).hexdigest()


def load_json(path: Path, expected_format: str):
    value = json.loads(path.read_text())
    if (
        value.get("format") != expected_format
        or value.get("curve") != "P-224"
        or value.get("standing") != "producer-unverified"
    ):
        raise ValueError(f"unqualified P-224 artifact: {path}")
    return value


def parse_subgroup_order(value) -> int:
    if not isinstance(value, str):
        raise ValueError("subgroup order must be an encoded integer")
    order = int(value, 0)
    if order <= 3:
        raise ValueError("invalid subgroup order")
    return order


def determinant3(matrix) -> int:
    return (
        matrix[0][0] * (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1])
        - matrix[0][1] * (matrix[1][0] * matrix[2][2] - matrix[1][2] * matrix[2][0])
        + matrix[0][2] * (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0])
    )


def solve_modular(matrix, target, modulus):
    augmented = [
        [matrix[row][column] % modulus for column in range(3)]
        + [target[row] % modulus]
        for row in range(3)
    ]
    for column in range(3):
        pivot = next(
            (row for row in range(column, 3) if augmented[row][column]),
            None,
        )
        if pivot is None:
            raise ValueError("source basis is singular modulo the subgroup order")
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        inverse = pow(augmented[column][column], -1, modulus)
        augmented[column] = [(value * inverse) % modulus for value in augmented[column]]
        for row in range(3):
            if row == column:
                continue
            scale = augmented[row][column]
            augmented[row] = [
                (left - scale * right) % modulus
                for left, right in zip(augmented[row], augmented[column])
            ]
    return tuple(row[3] for row in augmented)


def centered(value: int, modulus: int) -> int:
    value %= modulus
    return value - modulus if value > modulus // 2 else value


def source_reconstruction(matrix, coefficients, modulus):
    return tuple(
        sum(matrix[row][column] * coefficients[column] for column in range(3))
        % modulus
        for row in range(3)
    )


def load_fixture_inputs(artifacts_dir: Path, bridge_hash: str):
    inputs = {}
    fixtures = {}
    family_by_name = {}
    subgroup_order = None
    for family in FAMILIES:
        source_path = artifacts_dir / family.source_file
        source = load_json(source_path, family.source_format)
        inputs[source_path.name] = sha256(source_path)
        order = parse_subgroup_order(source["subgroup_order"])
        if subgroup_order is None:
            subgroup_order = order
        elif subgroup_order != order:
            raise ValueError("source fixture sets disagree on the subgroup order")
        for row in source.get("fixtures", []):
            name = row.get("name")
            scalars = row.get("construction_scalars")
            if (
                not name
                or name in fixtures
                or not isinstance(scalars, list)
                or len(scalars) != 3
                or not all(isinstance(value, int) for value in scalars)
            ):
                raise ValueError(f"malformed or duplicate source fixture {name}")
            fixtures[name] = tuple(scalars)
            family_by_name[name] = family

    if subgroup_order is None or len(fixtures) != 23:
        raise ValueError("expected 23 source fixtures")

    root_rows = {}
    for name, family in family_by_name.items():
        root_path = artifacts_dir / f"{family.root_prefix}{name.lower()}.json"
        root = load_json(root_path, family.root_format)
        inputs[root_path.name] = sha256(root_path)
        if (
            root.get("fixture") != name
            or root.get("bridge_sha256") != bridge_hash
            or root.get("root_count") != 12
            or root.get("quotient_dimension") != 12
            or not all(root.get("checks", {}).values())
        ):
            raise ValueError(f"unqualified root artifact for {name}")
        orbits = root.get("divisor_orbits", [])
        if len(orbits) != 2:
            raise ValueError(f"{name} does not have exactly two Tian orbits")
        root_rows[name] = (family.name, orbits)
    return subgroup_order, fixtures, root_rows, inputs


def load_orientation(artifacts_dir: Path, fixture_names, inputs):
    paths = (
        (
            "p224_additive_ladder.json",
            "nist-p224-additive-destination-ladder-v1",
        ),
        (
            "p224_interpolation_destination_orientation.json",
            "nist-p224-interpolation-destination-orientation-v1",
        ),
        (
            "p224_weight_four_rational_destination_orientation.json",
            "nist-p224-weight-four-rational-destination-orientation-v1",
        ),
    )
    payloads = []
    for filename, expected_format in paths:
        path = artifacts_dir / filename
        payload = load_json(path, expected_format)
        inputs[path.name] = sha256(path)
        if not all(payload.get("checks", {}).values()):
            raise ValueError(f"orientation checks failed in {filename}")
        payloads.append(payload)
    selected = payloads[-1].get("orientation", {}).get(
        "selected_divisor_sha256", {}
    )
    if set(selected) != set(fixture_names):
        raise ValueError("final orientation does not cover all 23 fixtures")
    for earlier in payloads[:-1]:
        prior = earlier.get("orientation", {}).get("selected_divisor_sha256", {})
        if any(selected.get(name) != digest for name, digest in prior.items()):
            raise ValueError("orientation receipts disagree on a retained sign")
    return selected


def build_context(bridge_path: Path):
    bridge_json = json.loads(bridge_path.read_text())
    if bridge_json.get("format") != "nist-p224-destination-weil-bridge-v1":
        raise ValueError("unexpected destination bridge")
    _, target, _, _, _, bridge_inputs = km.bridge.load_p224()
    origin = km.decode_divisor(bridge_json["canonical_origin_divisor"], target.field)
    target.check(origin, 3)
    ring = km.PlaneQuarticRing(target.field, target.quartic)
    conic, residual = km.origin_conic_and_residual(target, origin)
    base_space = km.conic_base_space(ring, conic)
    return bridge_json, bridge_inputs, target, ring, residual, base_space


def candidate_spaces(root_rows, selected, target, ring, residual):
    candidates = {}
    metadata = {}
    for name, (family, orbits) in root_rows.items():
        spaces = {}
        rows = []
        for orbit in orbits:
            encoded = orbit.get("representative_divisor")
            digest = orbit.get("divisor_sha256")
            indices = orbit.get("ordered_root_indices")
            if (
                not isinstance(encoded, dict)
                or json_digest(encoded) != digest
                or not isinstance(indices, list)
                or len(indices) != 6
                or len(set(indices)) != 6
            ):
                raise ValueError(f"malformed Tian orbit for {name}")
            divisor = km.decode_divisor(encoded, target.field)
            target.check(divisor, 3)
            space = km.divisor_space(ring, divisor, residual)
            if len(space) != 14:
                raise ValueError(f"{name} candidate does not encode at rank 14")
            spaces[digest] = space
            rows.append(
                {
                    "divisor_sha256": digest,
                    "matrix_sha256": km.matrix_digest(space),
                    "orientation": "selected" if digest == selected[name] else "alternate",
                    "ordered_root_indices": indices,
                }
            )
        if len(spaces) != 2 or sum(row["orientation"] == "selected" for row in rows) != 1:
            raise ValueError(f"{name} Tian pair does not contain one selected sign")
        candidates[name] = spaces
        metadata[name] = {"family": family, "candidates": rows}
    return candidates, metadata


def matching_digests(model, point, candidates):
    return sorted(
        digest for digest, space in candidates.items() if model.equal(point, space)
    )


def linear_combination(model, multiples, coefficients):
    summands = []
    for name, coefficient in zip(BASIS_NAMES, coefficients):
        if not coefficient:
            continue
        point = multiples[name][abs(coefficient)]
        if coefficient < 0:
            point = model.negate(point)
        summands.append(point)
    if not summands:
        return model.zero
    result = summands[0]
    for point in summands[1:]:
        result = model.add(result, point)
    return result


_WORKER_STATE = None


def basis_multiple_worker(task):
    name, maximum = task
    model, basis_spaces = _WORKER_STATE
    started = time.perf_counter()
    rows = [model.zero, basis_spaces[name]]
    while len(rows) <= maximum:
        rows.append(model.add(rows[-1], basis_spaces[name]))
    return name, km.bridge.encode(rows), time.perf_counter() - started


def decode_space_family(encoded, field):
    return [
        [
            [km.bridge.decode_p224(value, field) for value in matrix_row]
            for matrix_row in space
        ]
        for space in encoded
    ]


def verification_worker(task):
    kind, name = task
    model, multiples, coefficients, encoded_candidates, selected = _WORKER_STATE
    if kind == "fixture":
        addition_started = time.perf_counter()
        point = linear_combination(model, multiples, coefficients[name])
        addition_seconds = time.perf_counter() - addition_started
        equality_started = time.perf_counter()
        matches = matching_digests(model, point, encoded_candidates[name])
        equality_seconds = time.perf_counter() - equality_started
        if matches != [selected[name]]:
            raise AssertionError(f"{name} basis reconstruction matched {matches}")
        alternate = next(
            digest for digest in encoded_candidates[name] if digest != selected[name]
        )
        negation_started = time.perf_counter()
        negative = model.negate(point)
        negation_seconds = time.perf_counter() - negation_started
        equality_started = time.perf_counter()
        negative_matches = matching_digests(
            model, negative, encoded_candidates[name]
        )
        equality_seconds += time.perf_counter() - equality_started
        if negative_matches != [alternate]:
            raise AssertionError(f"{name} negative matched {negative_matches}")
        return {
            "kind": kind,
            "name": name,
            "selected_divisor_sha256": selected[name],
            "alternate_divisor_sha256": alternate,
            "reconstructed_matrix_sha256": km.matrix_digest(point),
            "negative_matrix_sha256": km.matrix_digest(negative),
            "addition_seconds": addition_seconds,
            "equality_seconds": equality_seconds,
            "negation_seconds": negation_seconds,
        }
    if kind == "P_basis_sign_mutation":
        flipped_p = list(multiples["P"])
        flipped_p[1] = model.negate(flipped_p[1])
        flipped = linear_combination(
            model,
            {
                **multiples,
                "P": flipped_p,
            },
            (1, 1, 0),
        )
        return {
            "kind": kind,
            "matches": matching_digests(
                model, flipped, encoded_candidates["P_plus_Q"]
            ),
        }
    if kind == "source_coefficient_mutation":
        mutated = linear_combination(model, multiples, (2, 1, 0))
        return {
            "kind": kind,
            "matches": matching_digests(
                model, mutated, encoded_candidates["P_plus_Q"]
            ),
        }
    raise ValueError(f"unknown verification task {kind}")


def build_certificate(
    bridge_path: Path,
    artifacts_dir: Path,
    protocol_path: Path,
    jobs: int = 6,
    progress=None,
):
    report = progress or (lambda _message: None)
    started = time.perf_counter()
    bridge_hash = sha256(bridge_path)
    subgroup_order, fixtures, root_rows, input_hashes = load_fixture_inputs(
        artifacts_dir, bridge_hash
    )
    selected = load_orientation(artifacts_dir, fixtures, input_hashes)
    input_hashes[bridge_path.name] = bridge_hash
    input_hashes[protocol_path.name] = sha256(protocol_path)

    bridge_json, bridge_inputs, target, ring, residual, base_space = build_context(
        bridge_path
    )
    for filename, digest in bridge_inputs.items():
        input_hashes.setdefault(filename, digest)
    encoded_candidates, candidate_metadata = candidate_spaces(
        root_rows, selected, target, ring, residual
    )

    basis_vectors = [fixtures[name] for name in BASIS_NAMES]
    basis_matrix = [
        [basis_vectors[column][row] for column in range(3)]
        for row in range(3)
    ]
    determinant = determinant3(basis_matrix)
    if determinant != -18 or determinant % subgroup_order == 0:
        raise ValueError("source basis determinant changed or is not a unit")

    coefficients = {}
    for name, vector in fixtures.items():
        modular = solve_modular(basis_matrix, vector, subgroup_order)
        signed = tuple(centered(value, subgroup_order) for value in modular)
        if source_reconstruction(basis_matrix, signed, subgroup_order) != tuple(
            value % subgroup_order for value in vector
        ):
            raise AssertionError(f"source coefficient replay failed for {name}")
        if max(abs(value) for value in signed) > 4:
            raise ValueError(f"{name} left the frozen small fixture lattice")
        coefficients[name] = signed

    model_started = time.perf_counter()
    model = km.KhuriMakdisiLarge(ring, base_space)
    model_seconds = time.perf_counter() - model_started
    report(f"model initialized in {model_seconds:.6f}s")
    if jobs < 1:
        raise ValueError("jobs must be positive")
    basis_spaces = {
        name: encoded_candidates[name][selected[name]] for name in BASIS_NAMES
    }
    maximum = {
        name: max(abs(coefficients[fixture][index]) for fixture in fixtures)
        for index, name in enumerate(BASIS_NAMES)
    }
    multiples = {}
    multiplication_started = time.perf_counter()
    global _WORKER_STATE
    _WORKER_STATE = (model, basis_spaces)
    context = multiprocessing.get_context("fork")
    with context.Pool(min(jobs, len(BASIS_NAMES))) as pool:
        multiple_results = pool.map(
            basis_multiple_worker,
            [(name, maximum[name]) for name in BASIS_NAMES],
        )
    _WORKER_STATE = None
    multiple_seconds_by_basis = {}
    for name, encoded_rows, seconds in multiple_results:
        multiples[name] = decode_space_family(encoded_rows, target.field)
        multiple_seconds_by_basis[name] = seconds
        report(
            f"precomputed {maximum[name]} multiples of pi({name}) "
            f"in {seconds:.6f}s"
        )
    multiplication_seconds = time.perf_counter() - multiplication_started

    tasks = [("fixture", name) for name in sorted(fixtures)] + [
        ("P_basis_sign_mutation", "P_plus_Q"),
        ("source_coefficient_mutation", "P_plus_Q"),
    ]
    _WORKER_STATE = (
        model,
        multiples,
        coefficients,
        encoded_candidates,
        selected,
    )
    verification_results = []
    with context.Pool(min(jobs, len(tasks))) as pool:
        for row in pool.imap_unordered(verification_worker, tasks):
            verification_results.append(row)
            report(
                f"{row.get('name', row['kind'])}: "
                f"{row['kind']} completed"
            )
    _WORKER_STATE = None

    result_by_name = {
        row["name"]: row for row in verification_results if row["kind"] == "fixture"
    }
    if set(result_by_name) != set(fixtures):
        raise AssertionError("parallel replay omitted a fixture")
    fixture_rows = []
    for name in sorted(fixtures):
        row = result_by_name[name]
        fixture_rows.append(
            {
                "name": name,
                "family": candidate_metadata[name]["family"],
                "construction_scalars": list(fixtures[name]),
                "basis_coefficients": list(coefficients[name]),
                "selected_divisor_sha256": row["selected_divisor_sha256"],
                "alternate_divisor_sha256": row["alternate_divisor_sha256"],
                "reconstructed_matrix_sha256": row[
                    "reconstructed_matrix_sha256"
                ],
                "negative_matrix_sha256": row["negative_matrix_sha256"],
                "selected_match_unique": True,
                "alternate_negative_match_unique": True,
            }
        )

    p_plus_q = (1, 1, 0)
    if coefficients.get("P_plus_Q") != p_plus_q:
        raise AssertionError("P+Q source coefficients changed")
    result_by_kind = {
        row["kind"]: row for row in verification_results if row["kind"] != "fixture"
    }
    flipped_matches = result_by_kind["P_basis_sign_mutation"]["matches"]
    if flipped_matches:
        raise AssertionError("P-basis sign mutation survived")
    coefficient_matches = result_by_kind["source_coefficient_mutation"]["matches"]
    if coefficient_matches:
        raise AssertionError("P+Q coefficient mutation survived")

    elapsed = time.perf_counter() - started
    return {
        "format": "nist-p224-basis-homomorphism-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "input_sha256": dict(sorted(input_hashes.items())),
        "source_basis": {
            "names": list(BASIS_NAMES),
            "construction_scalar_columns": [list(row) for row in basis_vectors],
            "integer_determinant": determinant,
            "determinant_is_unit_mod_subgroup_order": True,
            "subgroup_order": hex(subgroup_order),
            "maximum_absolute_fixture_coefficient": max(
                abs(value) for row in coefficients.values() for value in row
            ),
        },
        "destination_model": {
            "algorithm": "Khuri-Makdisi large model",
            "base_divisor_degree": model.base_degree,
            "point_space_rank": 14,
            "basis_matrix_sha256": {
                name: km.matrix_digest(space) for name, space in basis_spaces.items()
            },
            "canonical_origin_divisor_sha256": json_digest(
                bridge_json["canonical_origin_divisor"]
            ),
        },
        "finite_homomorphism_certificate": {
            "fixture_count": len(fixture_rows),
            "basis_fixture_count": len(BASIS_NAMES),
            "nonbasis_fixture_count": len(fixture_rows) - len(BASIS_NAMES),
            "fixtures": fixture_rows,
        },
        "mutation_controls": {
            "P_basis_sign_flipped_for_P_plus_Q": {
                "matches": flipped_matches,
                "rejected": True,
            },
            "P_plus_Q_coefficient_changed_to_2P_plus_Q": {
                "matches": coefficient_matches,
                "rejected": True,
            },
        },
        "checks": {
            "basis_determinant_is_minus_eighteen_and_a_unit": True,
            "all_23_source_scalar_vectors_reconstructed": True,
            "all_46_candidate_spaces_have_rank_fourteen": True,
            "all_23_basis_combinations_match_exactly_the_selected_class": True,
            "all_23_negatives_match_exactly_the_alternate_class": True,
            "nonbasis_mixed_coefficient_fixture_present": any(
                name not in BASIS_NAMES
                and sum(value != 0 for value in coefficients[name]) >= 2
                for name in fixtures
            ),
            "basis_sign_mutation_rejected": True,
            "source_coefficient_mutation_rejected": True,
        },
        "operation_wall_seconds": {
            "model_setup": model_seconds,
            "basis_multiple_precomputation": multiplication_seconds,
            "basis_multiple_worker_sum": sum(multiple_seconds_by_basis.values()),
            "fixture_linear_combinations_worker_sum": sum(
                row["addition_seconds"] for row in result_by_name.values()
            ),
            "fixture_class_equalities_worker_sum": sum(
                row["equality_seconds"] for row in result_by_name.values()
            ),
            "fixture_negations_worker_sum": sum(
                row["negation_seconds"] for row in result_by_name.values()
            ),
        },
        "parallel_jobs": jobs,
        "measured_wall_seconds": elapsed,
        "global_source_map_verified": False,
        "exceptional_fibers_verified": False,
        "selected_kernel_verified": False,
        "polarized_dual_composition_verified": False,
        "complexity_reduction_established": False,
        "scope": (
            "exact three-basis destination-group reconstruction of 23 retained "
            "P-224 fixtures and their inverse Tian lifts; finite evidence only, "
            "with no generic odd section, exceptional atlas, kernel certificate, "
            "transpose, pi-dagger*pi=[3], P-256 reconstruction, independent "
            "Frobenius certificate, DLP reduction, or speedup"
        ),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--bridge",
        type=Path,
        default=ROOT / "artifacts" / "p224_destination_weil_bridge.json",
    )
    parser.add_argument("--artifacts-dir", type=Path, default=ROOT / "artifacts")
    parser.add_argument(
        "--protocol",
        type=Path,
        default=ROOT / "P224_BASIS_HOMOMORPHISM_PROTOCOL.md",
    )
    parser.add_argument("--out", type=Path)
    parser.add_argument("--progress", action="store_true")
    parser.add_argument("--jobs", type=int, default=6)
    args = parser.parse_args()
    result = build_certificate(
        args.bridge,
        args.artifacts_dir,
        args.protocol,
        args.jobs,
        (lambda message: print(message, flush=True)) if args.progress else None,
    )
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.out:
        args.out.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
