#!/usr/bin/env python3
"""Fit and test the frozen weight-three P-224 rational divisor model.

Only the thirteen preregistered training fixtures enter the six 13-by-14
constraint matrices.  The four held-out fixtures are decoded after all six
coefficient pairs are fixed.  Acceptance requires rank thirteen, a nonzero
denominator, and exact reproduction of every held-out symmetric divisor
coordinate.  This finite-fixture acceptance is not a symbolic global-map or
exceptional-chart proof.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
from pathlib import Path


ROOT = Path(__file__).parents[1]


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


orient = load_module(
    "p224_interpolation_orient", ROOT / "src" / "p224_interpolation_orient.py"
)
symmetric = load_module(
    "p224_symmetric_ladder", ROOT / "src" / "p224_symmetric_ladder.py"
)
interpolation = load_module(
    "p224_interpolation_status", ROOT / "src" / "p224_interpolation_status.py"
)
roots = orient.roots
fixtures = orient.fixtures
additive = orient.additive
bridge = roots.bridge

COORDINATE_NAMES = ("s1", "s2", "s3", "v0", "v1", "v2")


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rref(rows, width):
    matrix = [list(row) for row in rows]
    pivots = []
    pivot_row = 0
    for column in range(width):
        pivot = next(
            (
                index
                for index in range(pivot_row, len(matrix))
                if matrix[index][column]
            ),
            None,
        )
        if pivot is None:
            continue
        matrix[pivot_row], matrix[pivot] = matrix[pivot], matrix[pivot_row]
        inverse = matrix[pivot_row][column].inverse()
        matrix[pivot_row] = [value * inverse for value in matrix[pivot_row]]
        for index in range(len(matrix)):
            if index == pivot_row or not matrix[index][column]:
                continue
            scale = matrix[index][column]
            matrix[index] = [
                left - scale * right
                for left, right in zip(matrix[index], matrix[pivot_row])
            ]
        pivots.append(column)
        pivot_row += 1
        if pivot_row == len(matrix):
            break
    return matrix, pivots


def unique_projective_kernel(rows, width, field):
    matrix, pivots = rref(rows, width)
    free = [column for column in range(width) if column not in pivots]
    if len(pivots) != width - 1 or len(free) != 1:
        raise ValueError(
            f"constraint matrix has rank {len(pivots)} and nullity {len(free)}"
        )
    free_column = free[0]
    vector = [field.zero for _ in range(width)]
    vector[free_column] = field.one
    for row_index, pivot_column in enumerate(pivots):
        vector[pivot_column] = -matrix[row_index][free_column]
    if any(
        sum((coefficient * value for coefficient, value in zip(row, vector)), field.zero)
        for row in rows
    ):
        raise AssertionError("computed vector is not in the constraint kernel")
    return len(pivots), free_column, vector


def evaluate_polynomial(coefficients, features, field):
    return sum(
        (coefficient * value for coefficient, value in zip(coefficients, features)),
        field.zero,
    )


def load_selected_samples(
    additive_fixtures_path: Path,
    source_path: Path,
    systems_path: Path,
    orientation_path: Path,
    roots_dir: Path,
):
    additive_fixtures = orient.load_json(
        additive_fixtures_path, "nist-p224-additive-source-fixtures-v1"
    )
    source = orient.load_json(
        source_path, "nist-p224-interpolation-source-fixtures-v1"
    )
    systems = orient.load_json(
        systems_path, "nist-p224-interpolation-tian-systems-v1"
    )
    orientation = orient.load_json(
        orientation_path, "nist-p224-interpolation-destination-orientation-v1"
    )
    if (
        source.get("input_sha256", {}).get("p224_additive_source_fixtures.json")
        != sha256(additive_fixtures_path)
        or systems.get("source_fixtures_sha256") != sha256(source_path)
        or orientation.get("input_sha256", {}).get(
            "p224_interpolation_source_fixtures.json"
        )
        != sha256(source_path)
        or orientation.get("input_sha256", {}).get(
            "p224_interpolation_tian_systems.json"
        )
        != sha256(systems_path)
        or not orientation.get("all_destination_signs_oriented")
        or not all(orientation.get("checks", {}).values())
    ):
        raise ValueError("unqualified interpolation-fit inputs")

    _, target, _, _, _, _ = bridge.load_p224()
    field = target.field
    source_rows = {
        row["name"]: row for row in additive_fixtures.get("fixtures", [])
    }
    source_rows.update({row["name"]: row for row in source.get("fixtures", [])})
    selected = orientation.get("orientation", {}).get(
        "selected_divisor_sha256", {}
    )
    all_names = source.get("training_names", []) + source.get("heldout_names", [])
    if set(source_rows) != set(all_names) or set(selected) != set(all_names):
        raise ValueError("source or selected fixture set is incomplete")

    input_hashes = {
        "p224_additive_source_fixtures.json": sha256(additive_fixtures_path),
        "p224_interpolation_source_fixtures.json": sha256(source_path),
        "p224_interpolation_tian_systems.json": sha256(systems_path),
        "p224_interpolation_destination_orientation.json": sha256(orientation_path),
    }
    samples = {}
    for name in all_names:
        if name in additive.FIXTURE_ORDER:
            path = roots_dir / f"p224_additive_root_{additive.FIXTURE_SLUGS[name]}.json"
            expected_format = "nist-p224-additive-tian-roots-v1"
        else:
            path = roots_dir / f"p224_interpolation_root_{name.lower()}.json"
            expected_format = "nist-p224-interpolation-tian-roots-v1"
        artifact = orient.load_json(path, expected_format)
        if artifact.get("fixture") != name or not all(
            artifact.get("checks", {}).values()
        ):
            raise ValueError(f"unqualified root artifact for {name}")
        input_hashes[path.name] = sha256(path)
        chosen = [
            row
            for row in artifact.get("divisor_orbits", [])
            if row.get("divisor_sha256") == selected[name]
        ]
        if len(chosen) != 1:
            raise ValueError(f"selected divisor for {name} is absent or ambiguous")
        divisor = symmetric.decode_divisor(
            chosen[0]["representative_divisor"], field
        )
        target.check(divisor, 3)
        coordinates = symmetric.symmetric_coordinates(divisor, field)
        if symmetric.divisor_from_symmetric(coordinates, field) != divisor:
            raise AssertionError(f"{name} symmetric divisor round trip failed")
        argument = additive.decode_argument(source_rows[name]["source_argument"], field)
        samples[name] = {
            "argument": argument,
            "coordinates": coordinates,
            "source_argument_sha256": source_rows[name]["source_argument_sha256"],
            "divisor_sha256": selected[name],
        }
    return field, source, input_hashes, samples


def build_certificate(
    additive_fixtures_path: Path,
    source_path: Path,
    systems_path: Path,
    orientation_path: Path,
    roots_dir: Path,
):
    field, source, input_hashes, samples = load_selected_samples(
        additive_fixtures_path,
        source_path,
        systems_path,
        orientation_path,
        roots_dir,
    )
    training_names = source["training_names"]
    heldout_names = source["heldout_names"]
    if training_names != list(additive.FIXTURE_ORDER) + list(fixtures.NEW_TRAINING):
        raise ValueError("training order changed")
    if heldout_names != list(fixtures.NEW_HELDOUT):
        raise ValueError("held-out order changed")
    exponents = interpolation.weighted_basis(3)
    if len(exponents) != 7:
        raise AssertionError("weight-three feature basis changed")
    evaluations = {
        name: interpolation.evaluate_features(
            samples[name]["argument"], exponents, field
        )
        for name in training_names + heldout_names
    }
    if interpolation.rank(
        [evaluations[name] for name in training_names], len(exponents)
    ) != len(exponents):
        raise ValueError("training feature evaluations lost rank")

    coordinate_models = []
    denominators_nonzero = {"training": True, "heldout": True}
    coordinates_reproduced = {"training": True, "heldout": True}
    failures = []
    for coordinate_index, coordinate_name in enumerate(COORDINATE_NAMES):
        constraint_rows = []
        for name in training_names:
            feature_row = evaluations[name]
            target = samples[name]["coordinates"][coordinate_index]
            constraint_rows.append(
                feature_row + [-(target * value) for value in feature_row]
            )
        rank, free_column, coefficients = unique_projective_kernel(
            constraint_rows, 2 * len(exponents), field
        )
        numerator = coefficients[: len(exponents)]
        denominator = coefficients[len(exponents) :]
        evaluations_out = []
        for role, names in (("training", training_names), ("heldout", heldout_names)):
            for name in names:
                feature_row = evaluations[name]
                denominator_value = evaluate_polynomial(
                    denominator, feature_row, field
                )
                if not denominator_value:
                    denominators_nonzero[role] = False
                    coordinates_reproduced[role] = False
                    failure = {
                        "coordinate": coordinate_name,
                        "name": name,
                        "role": role,
                        "reason": "zero_denominator",
                        "target": bridge.encode(
                            samples[name]["coordinates"][coordinate_index]
                        ),
                    }
                    failures.append(failure)
                    evaluations_out.append(
                        {
                            "name": name,
                            "role": role,
                            "denominator": bridge.encode(denominator_value),
                            "exact_match": False,
                            "failure": "zero_denominator",
                        }
                    )
                    continue
                numerator_value = evaluate_polynomial(numerator, feature_row, field)
                predicted = numerator_value / denominator_value
                target = samples[name]["coordinates"][coordinate_index]
                if predicted != target:
                    coordinates_reproduced[role] = False
                    failures.append(
                        {
                            "coordinate": coordinate_name,
                            "name": name,
                            "role": role,
                            "reason": "coordinate_mismatch",
                            "target": bridge.encode(target),
                            "predicted": bridge.encode(predicted),
                            "residual": bridge.encode(predicted - target),
                        }
                    )
                evaluations_out.append(
                    {
                        "name": name,
                        "role": role,
                        "denominator": bridge.encode(denominator_value),
                        "exact_match": predicted == target,
                    }
                )
        coordinate_models.append(
            {
                "coordinate": coordinate_name,
                "constraint_rank": rank,
                "constraint_nullity": 2 * len(exponents) - rank,
                "normalizing_free_column": free_column,
                "numerator_coefficients": bridge.encode(numerator),
                "denominator_coefficients": bridge.encode(denominator),
                "evaluations": evaluations_out,
            }
        )

    checks = {
        "heldout_samples_excluded_from_fit": True,
        "training_feature_rank_seven": True,
        "all_six_constraint_matrices_rank_thirteen": True,
        "all_six_coefficient_nullspaces_one_dimensional": True,
        "all_training_denominators_nonzero": denominators_nonzero["training"],
        "all_training_coordinates_reproduced_exactly": coordinates_reproduced[
            "training"
        ],
        "all_heldout_denominators_nonzero": denominators_nonzero["heldout"],
        "all_four_heldout_divisors_reproduced_exactly": coordinates_reproduced[
            "heldout"
        ],
    }
    accepted = all(checks.values())
    result = {
        "format": "nist-p224-weight-three-interpolation-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "input_sha256": input_hashes,
        "model": {
            "source_features": [list(exponent) for exponent in exponents],
            "source_feature_weights": [
                sum(
                    2 * exponent[2 * index] + 3 * exponent[2 * index + 1]
                    for index in range(3)
                )
                for exponent in exponents
            ],
            "destination_coordinates": list(COORDINATE_NAMES),
            "divisor_chart": "U=X^3-s1*X^2+s2*X-s3; V=v0+v1*X+v2*X^2",
            "fit": "one independent weight-three numerator and denominator per destination coordinate",
        },
        "training_names": training_names,
        "heldout_names": heldout_names,
        "training_sample_count": len(training_names),
        "heldout_sample_count": len(heldout_names),
        "coordinate_models": coordinate_models,
        "selected_samples": {
            name: {
                "source_argument_sha256": samples[name]["source_argument_sha256"],
                "divisor_sha256": samples[name]["divisor_sha256"],
                "symmetric_coordinates": bridge.encode(samples[name]["coordinates"]),
            }
            for name in training_names + heldout_names
        },
        "checks": checks,
        "frozen_weight_three_rung_accepted": accepted,
        "frozen_weight_three_rung_rejected": not accepted,
        "symbolic_global_map_verified": False,
        "exceptional_charts_verified": False,
        "polarized_dual_composition_verified": False,
        "complexity_reduction_established": False,
        "scope": (
            (
                "unique weight-three rational coordinate pairs on thirteen frozen "
                "training fixtures with four exact independent held-out matches"
                if accepted
                else "frozen weight-three rational rung rejected by independent held-out fixtures"
            )
            + "; no symbolic global identity, exceptional-chart coverage, transpose, "
            "pi-dagger*pi=[3], DLP reduction, or speedup"
        ),
    }
    if failures:
        result["rejection"] = {
            "failure_count": len(failures),
            "first_failure": failures[0],
            "failures": failures,
            "next_action": (
                "preserve the frozen 13+4 rejection and preregister the smallest next "
                "weighted-degree rung with fresh training and held-out fixtures"
            ),
        }
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--additive-fixtures",
        type=Path,
        default=ROOT / "artifacts" / "p224_additive_source_fixtures.json",
    )
    parser.add_argument(
        "--source",
        type=Path,
        default=ROOT / "artifacts" / "p224_interpolation_source_fixtures.json",
    )
    parser.add_argument(
        "--systems",
        type=Path,
        default=ROOT / "artifacts" / "p224_interpolation_tian_systems.json",
    )
    parser.add_argument(
        "--orientation",
        type=Path,
        default=ROOT
        / "artifacts"
        / "p224_interpolation_destination_orientation.json",
    )
    parser.add_argument("--roots-dir", type=Path, default=ROOT / "artifacts")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    result = build_certificate(
        args.additive_fixtures,
        args.source,
        args.systems,
        args.orientation,
        args.roots_dir,
    )
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.out:
        args.out.write_text(encoded)
    else:
        print(encoded, end="")
    return 0 if result["frozen_weight_three_rung_accepted"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
