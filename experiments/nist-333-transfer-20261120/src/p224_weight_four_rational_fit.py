#!/usr/bin/env python3
"""Fit and test the frozen shared-denominator weight-four P-224 model."""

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


base_fit = load_module(
    "p224_interpolation_fit", ROOT / "src" / "p224_interpolation_fit.py"
)
orient = load_module(
    "p224_weight_four_rational_orient",
    ROOT / "src" / "p224_weight_four_rational_orient.py",
)
roots = orient.roots
fixtures = roots.fixtures
additive = roots.additive
symmetric = base_fit.symmetric
interpolation = base_fit.interpolation
bridge = roots.bridge

COORDINATE_NAMES = base_fit.COORDINATE_NAMES


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_json(path: Path, expected_format: str):
    value = json.loads(path.read_text())
    if value.get("format") != expected_format or value.get("curve") != "P-224":
        raise ValueError(f"unexpected artifact at {path}")
    return value


def root_path(name: str, roots_dir: Path):
    if name in additive.FIXTURE_ORDER:
        return (
            roots_dir / f"p224_additive_root_{additive.FIXTURE_SLUGS[name]}.json",
            "nist-p224-additive-tian-roots-v1",
        )
    if name in roots.base.FIXTURE_ORDER:
        return (
            roots_dir / f"p224_interpolation_root_{name.lower()}.json",
            "nist-p224-interpolation-tian-roots-v1",
        )
    if name in roots.FIXTURE_ORDER:
        return (
            roots_dir / f"p224_weight_four_rational_root_{name.lower()}.json",
            "nist-p224-weight-four-rational-tian-roots-v1",
        )
    raise ValueError(f"unknown fixture {name}")


def load_selected_samples(
    additive_path: Path,
    prior_source_path: Path,
    prior_systems_path: Path,
    prior_orientation_path: Path,
    source_path: Path,
    systems_path: Path,
    acquisition_path: Path,
    orientation_path: Path,
    roots_dir: Path,
    protocol_path: Path,
):
    retained = load_json(additive_path, "nist-p224-additive-source-fixtures-v1")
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
    orientation = load_json(
        orientation_path,
        "nist-p224-weight-four-rational-destination-orientation-v1",
    )
    if (
        prior_systems.get("source_fixtures_sha256") != sha256(prior_source_path)
        or prior_orientation.get("input_sha256", {}).get(additive_path.name)
        != sha256(additive_path)
        or prior_orientation.get("input_sha256", {}).get(prior_source_path.name)
        != sha256(prior_source_path)
        or prior_orientation.get("input_sha256", {}).get(prior_systems_path.name)
        != sha256(prior_systems_path)
        or source.get("input_sha256", {}).get(prior_orientation_path.name)
        != sha256(prior_orientation_path)
        or source.get("input_sha256", {}).get(additive_path.name)
        != sha256(additive_path)
        or source.get("input_sha256", {}).get(prior_source_path.name)
        != sha256(prior_source_path)
        or source.get("input_sha256", {}).get(protocol_path.name)
        != sha256(protocol_path)
        or systems.get("additive_fixtures_sha256") != sha256(additive_path)
        or systems.get("source_fixtures_sha256") != sha256(source_path)
        or systems.get("protocol_sha256") != sha256(protocol_path)
        or acquisition.get("input_sha256", {}).get(source_path.name)
        != sha256(source_path)
        or acquisition.get("input_sha256", {}).get(systems_path.name)
        != sha256(systems_path)
        or orientation.get("input_sha256", {}).get(acquisition_path.name)
        != sha256(acquisition_path)
        or orientation.get("input_sha256", {}).get(source_path.name)
        != sha256(source_path)
        or orientation.get("input_sha256", {}).get(systems_path.name)
        != sha256(systems_path)
        or orientation.get("input_sha256", {}).get(protocol_path.name)
        != sha256(protocol_path)
        or not orientation.get("all_destination_signs_oriented")
        or not all(orientation.get("checks", {}).values())
    ):
        raise ValueError("unqualified weight-four rational fit inputs")

    _, target, _, _, _, _ = bridge.load_p224()
    field = target.field
    source_rows = {row["name"]: row for row in retained.get("fixtures", [])}
    source_rows.update(
        {row["name"]: row for row in prior_source.get("fixtures", [])}
    )
    source_rows.update({row["name"]: row for row in source.get("fixtures", [])})
    training_names = source.get("training_names", [])
    heldout_names = source.get("heldout_names", [])
    all_names = training_names + heldout_names
    if (
        training_names
        != prior_source.get("training_names", []) + list(fixtures.NEW_TRAINING)
        or heldout_names != list(fixtures.NEW_HELDOUT)
        or set(source.get("excluded_exposed_heldout_names", []))
        & set(all_names)
        or not set(all_names).issubset(source_rows)
    ):
        raise ValueError("weight-four rational fit split changed")

    selected = orientation.get("orientation", {}).get(
        "selected_divisor_sha256", {}
    )
    expected_selected = set(prior_source.get("training_names", [])) | set(
        prior_source.get("heldout_names", [])
    ) | set(roots.FIXTURE_ORDER)
    if set(selected) != expected_selected:
        raise ValueError("weight-four rational orientation is incomplete")

    input_hashes = {
        additive_path.name: sha256(additive_path),
        prior_source_path.name: sha256(prior_source_path),
        prior_systems_path.name: sha256(prior_systems_path),
        prior_orientation_path.name: sha256(prior_orientation_path),
        source_path.name: sha256(source_path),
        systems_path.name: sha256(systems_path),
        acquisition_path.name: sha256(acquisition_path),
        orientation_path.name: sha256(orientation_path),
        protocol_path.name: sha256(protocol_path),
    }
    samples = {}
    for name in all_names:
        path, expected_format = root_path(name, roots_dir)
        artifact = load_json(path, expected_format)
        bound_hash = (
            orientation.get("input_sha256", {}).get(path.name)
            if name in roots.FIXTURE_ORDER
            else prior_orientation.get("input_sha256", {}).get(path.name)
        )
        if (
            artifact.get("fixture") != name
            or bound_hash != sha256(path)
            or not all(artifact.get("checks", {}).values())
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


def evaluate_polynomial(coefficients, features, field):
    return sum(
        (coefficient * value for coefficient, value in zip(coefficients, features)),
        field.zero,
    )


def build_certificate(
    additive_path: Path,
    prior_source_path: Path,
    prior_systems_path: Path,
    prior_orientation_path: Path,
    source_path: Path,
    systems_path: Path,
    acquisition_path: Path,
    orientation_path: Path,
    roots_dir: Path,
    protocol_path: Path,
):
    field, source, input_hashes, samples = load_selected_samples(
        additive_path,
        prior_source_path,
        prior_systems_path,
        prior_orientation_path,
        source_path,
        systems_path,
        acquisition_path,
        orientation_path,
        roots_dir,
        protocol_path,
    )
    training_names = source["training_names"]
    heldout_names = source["heldout_names"]
    exponents = interpolation.weighted_basis(4)
    if len(exponents) != 13:
        raise AssertionError("weight-four feature basis changed")
    evaluations = {
        name: interpolation.evaluate_features(
            samples[name]["argument"], exponents, field
        )
        for name in training_names + heldout_names
    }
    evaluation_rank = interpolation.rank(
        [evaluations[name] for name in training_names], len(exponents)
    )
    if evaluation_rank != len(exponents):
        raise ValueError(f"training feature matrix has rank {evaluation_rank}")

    feature_count = len(exponents)
    numerator_count = len(COORDINATE_NAMES)
    width = (numerator_count + 1) * feature_count
    constraint_rows = []
    for name in training_names:
        features = evaluations[name]
        for coordinate_index in range(numerator_count):
            target = samples[name]["coordinates"][coordinate_index]
            row = [field.zero for _ in range(width)]
            start = coordinate_index * feature_count
            row[start : start + feature_count] = features
            row[numerator_count * feature_count :] = [
                -(target * value) for value in features
            ]
            constraint_rows.append(row)
    reduced, pivots = base_fit.rref(constraint_rows, width)
    rank = len(pivots)
    free_columns = [column for column in range(width) if column not in pivots]
    free_column = free_columns[0] if len(free_columns) == 1 else None
    coefficients = None
    if free_column is not None and rank == width - 1:
        coefficients = [field.zero for _ in range(width)]
        coefficients[free_column] = field.one
        for row_index, pivot_column in enumerate(pivots):
            coefficients[pivot_column] = -reduced[row_index][free_column]
        if any(
            sum(
                (coefficient * value for coefficient, value in zip(row, coefficients)),
                field.zero,
            )
            for row in constraint_rows
        ):
            raise AssertionError("computed shared-denominator vector is not in the kernel")
    numerators = (
        [
            coefficients[index * feature_count : (index + 1) * feature_count]
            for index in range(numerator_count)
        ]
        if coefficients is not None
        else None
    )
    denominator = (
        coefficients[numerator_count * feature_count :]
        if coefficients is not None
        else None
    )

    failures = (
        []
        if coefficients is not None
        else [
            {
                "reason": "nonunique_model",
                "constraint_rank": rank,
                "constraint_nullity": width - rank,
            }
        ]
    )
    denominators_nonzero = {
        "training": coefficients is not None,
        "heldout": coefficients is not None,
    }
    coordinates_reproduced = {
        "training": coefficients is not None,
        "heldout": coefficients is not None,
    }
    evaluation_rows = []
    for role, names in (
        (("training", training_names), ("heldout", heldout_names))
        if coefficients is not None
        else ()
    ):
        for name in names:
            features = evaluations[name]
            denominator_value = evaluate_polynomial(denominator, features, field)
            row = {
                "name": name,
                "role": role,
                "denominator": bridge.encode(denominator_value),
                "coordinates": [],
            }
            if not denominator_value:
                denominators_nonzero[role] = False
                coordinates_reproduced[role] = False
                failures.append(
                    {"name": name, "role": role, "reason": "zero_denominator"}
                )
                row["all_coordinates_match"] = False
                evaluation_rows.append(row)
                continue
            all_match = True
            for coordinate_index, coordinate_name in enumerate(COORDINATE_NAMES):
                numerator_value = evaluate_polynomial(
                    numerators[coordinate_index], features, field
                )
                predicted = numerator_value / denominator_value
                target = samples[name]["coordinates"][coordinate_index]
                exact = predicted == target
                all_match &= exact
                if not exact:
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
                row["coordinates"].append(
                    {"coordinate": coordinate_name, "exact_match": exact}
                )
            row["all_coordinates_match"] = all_match
            evaluation_rows.append(row)

    checks = {
        "fresh_heldout_samples_excluded_from_fit": True,
        "previously_exposed_heldouts_excluded_from_fit_and_test": True,
        "training_feature_rank_thirteen": True,
        "joint_constraint_matrix_rank_ninety": rank == 90,
        "joint_coefficient_nullspace_one_dimensional": width - rank == 1,
        "all_training_denominators_nonzero": denominators_nonzero["training"],
        "all_training_coordinates_reproduced_exactly": coordinates_reproduced[
            "training"
        ],
        "all_fresh_heldout_denominators_nonzero": denominators_nonzero["heldout"],
        "all_four_fresh_heldout_divisors_reproduced_exactly": (
            coordinates_reproduced["heldout"]
        ),
    }
    accepted = all(checks.values())
    result = {
        "format": "nist-p224-weight-four-rational-interpolation-v1",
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
            "fit": "six weight-four numerators with one shared weight-four denominator",
            "homogeneous_coefficient_count": width,
            "projective_degrees_of_freedom": width - 1,
        },
        "training_names": training_names,
        "heldout_names": heldout_names,
        "excluded_exposed_heldout_names": source[
            "excluded_exposed_heldout_names"
        ],
        "training_sample_count": len(training_names),
        "heldout_sample_count": len(heldout_names),
        "training_feature_rank": evaluation_rank,
        "constraint_rank": rank,
        "constraint_nullity": width - rank,
        "normalizing_free_column": free_column,
        "numerator_coefficients": (
            {
                name: bridge.encode(values)
                for name, values in zip(COORDINATE_NAMES, numerators)
            }
            if numerators is not None
            else None
        ),
        "shared_denominator_coefficients": (
            bridge.encode(denominator) if denominator is not None else None
        ),
        "evaluations": evaluation_rows,
        "selected_samples": {
            name: {
                "source_argument_sha256": samples[name]["source_argument_sha256"],
                "divisor_sha256": samples[name]["divisor_sha256"],
                "symmetric_coordinates": bridge.encode(samples[name]["coordinates"]),
            }
            for name in training_names + heldout_names
        },
        "checks": checks,
        "frozen_weight_four_rational_rung_accepted": accepted,
        "frozen_weight_four_rational_rung_rejected": not accepted,
        "symbolic_global_map_verified": False,
        "exceptional_charts_verified": False,
        "polarized_dual_composition_verified": False,
        "complexity_reduction_established": False,
        "scope": (
            (
                "unique shared-denominator weight-four model passes fifteen training "
                "and four fresh independent held-out fixtures"
                if accepted
                else "frozen shared-denominator weight-four rung rejected by fresh independent heldouts"
            )
            + "; finite fixture evidence only, with no symbolic global identity, "
            "exceptional-chart coverage, transpose, pi-dagger*pi=[3], DLP reduction, "
            "or speedup"
        ),
    }
    if failures:
        result["rejection"] = {
            "failure_count": len(failures),
            "first_failure": failures[0],
            "failures": failures,
        }
    return result


def main():
    parser = argparse.ArgumentParser()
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
        "--orientation",
        type=Path,
        default=ROOT
        / "artifacts"
        / "p224_weight_four_rational_destination_orientation.json",
    )
    parser.add_argument("--roots-dir", type=Path, default=ROOT / "artifacts")
    parser.add_argument(
        "--protocol", type=Path, default=ROOT / "WEIGHT_FOUR_RATIONAL_PROTOCOL.md"
    )
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    result = build_certificate(
        args.additive,
        args.prior_source,
        args.prior_systems,
        args.prior_orientation,
        args.source,
        args.systems,
        args.acquisition,
        args.orientation,
        args.roots_dir,
        args.protocol,
    )
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.out:
        args.out.write_text(encoded)
    else:
        print(encoded, end="")
    return 0 if result["frozen_weight_four_rational_rung_accepted"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
