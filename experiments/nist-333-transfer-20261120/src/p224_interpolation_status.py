#!/usr/bin/env python3
"""Audit whether the retained P-224 divisor samples determine a global map.

The source affine coordinate ring is a free module over
``F[x1,x2,x3]`` with basis ``y1^b1*y2^b2*y3^b3`` for ``bi in {0,1}``.
We use the elliptic weights ``wt(x)=2`` and ``wt(y)=3`` to enumerate exact
bounded-weight features.  For each of the six selected symmetric divisor
coordinates this module computes, over the actual P-224 working field,

* the source evaluation rank;
* consistency and uniqueness of a polynomial fit; and
* the rank/nullity of ``N(source)-target*D(source)=0`` for a rational fit.

The audit is an identifiability gate.  It does not accept an interpolant
without enough training samples and independent held-out fixtures.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import itertools
import json
import sys
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_symmetric_ladder", ROOT / "src" / "p224_symmetric_ladder.py"
)
symmetric_ladder = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["p224_symmetric_ladder"] = symmetric_ladder
SPEC.loader.exec_module(symmetric_ladder)
bridge = symmetric_ladder.bridge
additive = symmetric_ladder.additive


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(rows, width):
    matrix = [list(row) for row in rows]
    result = 0
    for column in range(width):
        pivot = next(
            (index for index in range(result, len(matrix)) if matrix[index][column]),
            None,
        )
        if pivot is None:
            continue
        matrix[result], matrix[pivot] = matrix[pivot], matrix[result]
        inverse = matrix[result][column].inverse()
        matrix[result] = [value * inverse for value in matrix[result]]
        for index in range(len(matrix)):
            if index == result or not matrix[index][column]:
                continue
            scale = matrix[index][column]
            matrix[index] = [
                left - scale * right
                for left, right in zip(matrix[index], matrix[result])
            ]
        result += 1
        if result == len(matrix):
            break
    return result


def weighted_basis(maximum_weight: int):
    """Return exponent tuples ``(x1,y1,x2,y2,x3,y3)`` up to a weight."""
    if maximum_weight < 0:
        raise ValueError("weight bound must be nonnegative")
    result = []
    for y_bits in itertools.product((0, 1), repeat=3):
        y_weight = 3 * sum(y_bits)
        if y_weight > maximum_weight:
            continue
        x_budget = (maximum_weight - y_weight) // 2
        for a1 in range(x_budget + 1):
            for a2 in range(x_budget - a1 + 1):
                for a3 in range(x_budget - a1 - a2 + 1):
                    result.append((a1, y_bits[0], a2, y_bits[1], a3, y_bits[2]))
    return sorted(
        result,
        key=lambda exponent: (
            sum(2 * exponent[2 * i] + 3 * exponent[2 * i + 1] for i in range(3)),
            exponent,
        ),
    )


def evaluate_features(argument, exponents, field):
    values = [coordinate for point in argument for coordinate in point]
    result = []
    for exponent in exponents:
        monomial = field.one
        for value, power in zip(values, exponent):
            monomial *= value**power
        result.append(monomial)
    return result


def load_samples(fixtures_path: Path, symmetric_path: Path):
    fixtures = json.loads(fixtures_path.read_text())
    symmetric = json.loads(symmetric_path.read_text())
    if (
        fixtures.get("format") != "nist-p224-additive-source-fixtures-v1"
        or symmetric.get("format") != "nist-p224-symmetric-additive-ladder-v1"
        or symmetric.get("input_sha256", {}).get(
            "p224_additive_source_fixtures.json"
        )
        != sha256(fixtures_path)
        or not symmetric.get("permutation_invariant_samples_ready")
        or not all(symmetric.get("checks", {}).values())
    ):
        raise ValueError("unqualified interpolation sample inputs")
    _, target, _, _, _, _ = bridge.load_p224()
    field = target.field
    source_rows = {row["name"]: row for row in fixtures.get("fixtures", [])}
    target_rows = {row["name"]: row for row in symmetric.get("fixtures", [])}
    if set(source_rows) != set(additive.FIXTURE_ORDER) or set(target_rows) != set(
        additive.FIXTURE_ORDER
    ):
        raise ValueError("interpolation fixtures are incomplete")
    samples = []
    for name in additive.FIXTURE_ORDER:
        source = source_rows[name]
        target_row = target_rows[name]
        selected = [
            row
            for row in target_row.get("candidates", [])
            if row.get("orientation") == "selected"
        ]
        if len(selected) != 1:
            raise ValueError(f"{name} does not have one selected symmetric sample")
        argument = additive.decode_argument(source["source_argument"], field)
        coordinates = tuple(
            bridge.decode_p224(value, field)
            for value in selected[0]["symmetric_coordinates"]
        )
        samples.append((name, argument, coordinates))
    return field, samples


def audit_degree(samples, field, maximum_weight):
    exponents = weighted_basis(maximum_weight)
    evaluations = [
        evaluate_features(argument, exponents, field)
        for _name, argument, _coordinates in samples
    ]
    feature_count = len(exponents)
    evaluation_rank = rank(evaluations, feature_count)
    coordinate_rows = []
    for coordinate_index, coordinate_name in enumerate(
        ("s1", "s2", "s3", "v0", "v1", "v2")
    ):
        targets = [coordinates[coordinate_index] for _, _, coordinates in samples]
        augmented_rank = rank(
            [row + [target] for row, target in zip(evaluations, targets)],
            feature_count + 1,
        )
        rational_rows = [
            row + [-(target * value) for value in row]
            for row, target in zip(evaluations, targets)
        ]
        rational_rank = rank(rational_rows, 2 * feature_count)
        rational_nullity = 2 * feature_count - rational_rank
        coordinate_rows.append(
            {
                "coordinate": coordinate_name,
                "polynomial_augmented_rank": augmented_rank,
                "polynomial_consistent": augmented_rank == evaluation_rank,
                "polynomial_unique": (
                    augmented_rank == evaluation_rank == feature_count
                ),
                "rational_constraint_rank": rational_rank,
                "rational_coefficient_nullity": rational_nullity,
                "rational_projective_solution_dimension": max(
                    rational_nullity - 1, -1
                ),
                "rational_unique_up_to_scale": rational_nullity == 1,
            }
        )
    return {
        "maximum_weight": maximum_weight,
        "feature_count": feature_count,
        "feature_exponents": [list(exponent) for exponent in exponents],
        "evaluation_rank": evaluation_rank,
        "minimum_generic_samples_for_polynomial_identification": feature_count,
        "minimum_generic_samples_for_rational_identification": 2
        * feature_count
        - 1,
        "coordinates": coordinate_rows,
        "all_coordinates_polynomially_identified": all(
            row["polynomial_unique"] for row in coordinate_rows
        ),
        "all_coordinates_rationally_identified": all(
            row["rational_unique_up_to_scale"] for row in coordinate_rows
        ),
    }


def build_status(fixtures_path: Path, symmetric_path: Path):
    field, samples = load_samples(fixtures_path, symmetric_path)
    audits = [audit_degree(samples, field, weight) for weight in (2, 3, 4, 6)]
    degree_three = next(row for row in audits if row["maximum_weight"] == 3)
    held_out_target = 4
    training_target = degree_three[
        "minimum_generic_samples_for_rational_identification"
    ]
    return {
        "format": "nist-p224-symmetric-interpolation-status-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "input_sha256": {
            "p224_additive_source_fixtures.json": sha256(fixtures_path),
            "p224_symmetric_ladder.json": sha256(symmetric_path),
        },
        "source_coordinate_ring_basis": {
            "monomial": "x1^a1*y1^b1*x2^a2*y2^b2*x3^a3*y3^b3",
            "constraints": "ai>=0; bi in {0,1}",
            "weights": {"x1": 2, "y1": 3, "x2": 2, "y2": 3, "x3": 2, "y3": 3},
            "justification": "each NIST factor is monic quadratic in y, so y_i^2 reduces to a cubic in x_i",
        },
        "sample_names": [name for name, _, _ in samples],
        "selected_sample_count": len(samples),
        "sample_dependence_warning": "P, Q, P+Q, and 2P are deliberately group-related; generic full rank must be checked on new fixtures",
        "degree_audits": audits,
        "global_interpolation_verified": False,
        "reason_not_verified": "four selected samples do not uniquely identify all six symmetric coordinates at the first sign-sensitive rational rung",
        "next_falsification_rung": {
            "model": "weighted-degree <=3 rational numerator and denominator for each of s1,s2,s3,v0,v1,v2",
            "why_weight_three": "weight three is the first rung containing source y-coordinates, which are needed to distinguish a signed map from its Kummer quotient",
            "required_generic_training_samples": training_target,
            "additional_training_samples_needed": training_target - len(samples),
            "required_independent_heldout_samples": held_out_target,
            "total_oriented_fixture_target": training_target + held_out_target,
            "accept": "all six coefficient pairs have one-dimensional nullspace and reproduce every held-out divisor exactly",
            "reject_or_escalate": "rank deficiency, zero denominators, or any held-out mismatch; then move to the next weighted-degree row without relaxing the held-out rule",
        },
        "scope": "exact identifiability/rank audit only; no interpolated map, exceptional-chart coverage, transpose, DLP reduction, or speed claim",
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--fixtures",
        type=Path,
        default=ROOT / "artifacts" / "p224_additive_source_fixtures.json",
    )
    parser.add_argument(
        "--symmetric",
        type=Path,
        default=ROOT / "artifacts" / "p224_symmetric_ladder.json",
    )
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    result = build_status(args.fixtures, args.symmetric)
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.out:
        args.out.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
