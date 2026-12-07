#!/usr/bin/env python3
"""Fit and test the frozen weight-four P-224 polynomial divisor model."""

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


fit = load_module("p224_interpolation_fit", ROOT / "src" / "p224_interpolation_fit.py")
bridge = fit.bridge


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def solve_square(evaluations, targets, field):
    width = len(evaluations)
    if any(len(row) != width for row in evaluations):
        raise ValueError("polynomial evaluation matrix is not square")
    reduced, pivots = fit.rref(
        [row + [target] for row, target in zip(evaluations, targets)], width
    )
    if pivots != list(range(width)):
        raise ValueError(f"polynomial evaluation matrix has rank {len(pivots)}")
    coefficients = [row[-1] for row in reduced]
    if any(
        fit.evaluate_polynomial(coefficients, row, field) != target
        for row, target in zip(evaluations, targets)
    ):
        raise AssertionError("polynomial solve did not replay its training values")
    return coefficients


def build_certificate(
    additive_fixtures_path: Path,
    source_path: Path,
    systems_path: Path,
    orientation_path: Path,
    roots_dir: Path,
    protocol_path: Path,
):
    field, source, input_hashes, samples = fit.load_selected_samples(
        additive_fixtures_path,
        source_path,
        systems_path,
        orientation_path,
        roots_dir,
    )
    input_hashes[protocol_path.name] = sha256(protocol_path)
    training_names = source["training_names"]
    heldout_names = source["heldout_names"]
    exponents = fit.interpolation.weighted_basis(4)
    if len(exponents) != 13:
        raise AssertionError("weight-four feature basis changed")
    evaluations = {
        name: fit.interpolation.evaluate_features(
            samples[name]["argument"], exponents, field
        )
        for name in training_names + heldout_names
    }
    training_evaluations = [evaluations[name] for name in training_names]
    evaluation_rank = fit.interpolation.rank(training_evaluations, len(exponents))
    if evaluation_rank != len(exponents):
        raise ValueError(f"training evaluation matrix has rank {evaluation_rank}")

    failures = []
    coordinate_models = []
    for coordinate_index, coordinate_name in enumerate(fit.COORDINATE_NAMES):
        targets = [
            samples[name]["coordinates"][coordinate_index]
            for name in training_names
        ]
        coefficients = solve_square(training_evaluations, targets, field)
        rows = []
        for role, names in (("training", training_names), ("heldout", heldout_names)):
            for name in names:
                predicted = fit.evaluate_polynomial(
                    coefficients, evaluations[name], field
                )
                target = samples[name]["coordinates"][coordinate_index]
                exact = predicted == target
                if not exact:
                    failures.append(
                        {
                            "coordinate": coordinate_name,
                            "name": name,
                            "role": role,
                            "target": bridge.encode(target),
                            "predicted": bridge.encode(predicted),
                            "residual": bridge.encode(predicted - target),
                        }
                    )
                rows.append({"name": name, "role": role, "exact_match": exact})
        coordinate_models.append(
            {
                "coordinate": coordinate_name,
                "coefficients": bridge.encode(coefficients),
                "evaluations": rows,
            }
        )

    training_exact = not any(row["role"] == "training" for row in failures)
    heldout_exact = not any(row["role"] == "heldout" for row in failures)
    checks = {
        "heldout_samples_excluded_from_fit": True,
        "training_evaluation_matrix_rank_thirteen": True,
        "all_six_polynomials_unique": True,
        "all_training_coordinates_reproduced_exactly": training_exact,
        "all_four_heldout_divisors_reproduced_exactly": heldout_exact,
    }
    accepted = all(checks.values())
    result = {
        "format": "nist-p224-weight-four-polynomial-interpolation-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "input_sha256": input_hashes,
        "model": {
            "source_features": [list(exponent) for exponent in exponents],
            "maximum_elliptic_weight": 4,
            "destination_coordinates": list(fit.COORDINATE_NAMES),
            "fit": "one polynomial per destination coordinate",
        },
        "training_names": training_names,
        "heldout_names": heldout_names,
        "training_sample_count": len(training_names),
        "heldout_sample_count": len(heldout_names),
        "training_evaluation_rank": evaluation_rank,
        "coordinate_models": coordinate_models,
        "checks": checks,
        "frozen_weight_four_polynomial_rung_accepted": accepted,
        "frozen_weight_four_polynomial_rung_rejected": not accepted,
        "symbolic_global_map_verified": False,
        "exceptional_charts_verified": False,
        "polarized_dual_composition_verified": False,
        "complexity_reduction_established": False,
        "scope": (
            (
                "unique weight-four polynomial coordinates pass thirteen training and four held-out fixtures"
                if accepted
                else "frozen weight-four polynomial rung rejected by independent held-out fixtures"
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
        default=ROOT / "artifacts" / "p224_interpolation_destination_orientation.json",
    )
    parser.add_argument("--roots-dir", type=Path, default=ROOT / "artifacts")
    parser.add_argument(
        "--protocol",
        type=Path,
        default=ROOT / "WEIGHT_FOUR_INTERPOLATION_PROTOCOL.md",
    )
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    result = build_certificate(
        args.additive_fixtures,
        args.source,
        args.systems,
        args.orientation,
        args.roots_dir,
        args.protocol,
    )
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.out:
        args.out.write_text(encoded)
    else:
        print(encoded, end="")
    return 0 if result["frozen_weight_four_polynomial_rung_accepted"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
