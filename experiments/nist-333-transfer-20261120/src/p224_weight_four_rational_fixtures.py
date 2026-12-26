#!/usr/bin/env python3
"""Build the frozen source fixtures for the weight-four rational rung."""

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


fixtures = load_module(
    "p224_interpolation_fixtures", ROOT / "src" / "p224_interpolation_fixtures.py"
)
additive = fixtures.additive
interpolation = fixtures.interpolation
bridge = additive.bridge
ft = additive.ft

NEW_TRAINING = {
    "three_Q": (9, 15, 21),
    "four_P": (4, 8, 16),
}

NEW_HELDOUT = {
    "three_R": (33, 39, 51),
    "P_plus_three_R": (34, 41, 55),
    "Q_plus_two_R": (25, 31, 41),
    "two_P_plus_two_Q_plus_R": (19, 27, 39),
}

ORIENTATION_RELATIONS = [
    ("two_Q", "Q", "three_Q"),
    ("three_P", "P", "four_P"),
    ("two_R", "R", "three_R"),
    ("P_plus_R", "two_R", "P_plus_three_R"),
    ("Q", "two_R", "Q_plus_two_R"),
    ("two_P_plus_Q", "Q_plus_R", "two_P_plus_two_Q_plus_R"),
]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_certificate(
    additive_path: Path,
    prior_source_path: Path,
    orientation_path: Path,
    weight_three_path: Path,
    weight_four_polynomial_path: Path,
    protocol_path: Path,
):
    retained = json.loads(additive_path.read_text())
    prior = json.loads(prior_source_path.read_text())
    orientation = json.loads(orientation_path.read_text())
    weight_three = json.loads(weight_three_path.read_text())
    weight_four_polynomial = json.loads(weight_four_polynomial_path.read_text())
    if retained != additive.build_fixtures():
        raise ValueError("retained additive source fixtures are not current")
    if (
        prior.get("format") != "nist-p224-interpolation-source-fixtures-v1"
        or not all(prior.get("checks", {}).values())
        or orientation.get("format")
        != "nist-p224-interpolation-destination-orientation-v1"
        or orientation.get("input_sha256", {}).get(
            "p224_interpolation_source_fixtures.json"
        )
        != sha256(prior_source_path)
        or not orientation.get("all_destination_signs_oriented")
        or not all(orientation.get("checks", {}).values())
        or not weight_three.get("frozen_weight_three_rung_rejected")
        or weight_three.get("frozen_weight_three_rung_accepted")
        or weight_three.get("rejection", {}).get("failure_count") != 24
        or not weight_four_polynomial.get(
            "frozen_weight_four_polynomial_rung_rejected"
        )
        or weight_four_polynomial.get(
            "frozen_weight_four_polynomial_rung_accepted"
        )
        or weight_four_polynomial.get("rejection", {}).get("failure_count") != 24
    ):
        raise ValueError("unqualified weight-four rational fixture inputs")

    setup, target, _labels, _functions, _r2, base_hashes = bridge.load_p224()
    field = target.field
    a = setup["a"]
    b = setup["b"]
    generator = setup["generic"][0]
    order = int(setup["curve"]["n"])
    scalar_vectors = {
        **{
            name: tuple(additive.CONSTRUCTION_SCALARS[name])
            for name in additive.FIXTURE_ORDER
        },
        **{
            row["name"]: tuple(row["construction_scalars"])
            for row in prior["fixtures"]
        },
        **NEW_TRAINING,
        **NEW_HELDOUT,
    }
    arguments = {}
    for name, scalars in scalar_vectors.items():
        argument = tuple(
            ft.nist.ec_mul(scalar, generator, a[index])
            for index, scalar in enumerate(scalars)
        )
        if any(point is None for point in argument):
            raise AssertionError(f"{name} contains an identity coordinate")
        for index, point in enumerate(argument):
            if not ft.nist.point_on_curve(point, a[index], b[index]):
                raise AssertionError(f"{name} coordinate {index} is off curve")
        if ft.scalar_product(order, argument, a) != (None, None, None):
            raise AssertionError(f"{name} is outside the declared subgroup product")
        arguments[name] = argument

    encodings = {name: bridge.encode(value) for name, value in arguments.items()}
    if len({fixtures.json_digest(value) for value in encodings.values()}) != len(
        encodings
    ):
        raise AssertionError("source fixture triples are not distinct")

    selected = set(prior["training_names"] + prior["heldout_names"])
    selected.update(additive.FIXTURE_ORDER)
    relation_rows = []
    for left, right, result in ORIENTATION_RELATIONS:
        if left not in selected or right not in selected:
            raise AssertionError(f"orientation inputs for {result} are not selected")
        expected = fixtures.vector_sum(scalar_vectors[left], scalar_vectors[right], order)
        if expected != tuple(value % order for value in scalar_vectors[result]):
            raise AssertionError(f"source scalar relation for {result} is false")
        selected.add(result)
        relation_rows.append(
            {
                "left": left,
                "right": right,
                "result": result,
                "selects": [result],
                "acceptance": "exactly one compatible destination sign assignment",
            }
        )

    training_names = list(prior["training_names"]) + list(NEW_TRAINING)
    heldout_names = list(NEW_HELDOUT)
    exponents = interpolation.weighted_basis(4)
    evaluations = [
        interpolation.evaluate_features(arguments[name], exponents, field)
        for name in training_names
    ]
    evaluation_rank = interpolation.rank(evaluations, len(exponents))
    if len(exponents) != 13 or evaluation_rank != 13:
        raise AssertionError("weight-four training feature rank changed")

    rows = []
    for name in list(NEW_TRAINING) + list(NEW_HELDOUT):
        encoded = encodings[name]
        rows.append(
            {
                "name": name,
                "role": "training" if name in NEW_TRAINING else "heldout",
                "construction_scalars": list(scalar_vectors[name]),
                "source_argument": encoded,
                "source_argument_sha256": fixtures.json_digest(encoded),
                "map_evaluator_input": "source_argument coordinates only",
            }
        )

    return {
        "format": "nist-p224-weight-four-rational-source-fixtures-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "input_sha256": {
            "p224_additive_source_fixtures.json": sha256(additive_path),
            "p224_interpolation_source_fixtures.json": sha256(prior_source_path),
            "p224_interpolation_destination_orientation.json": sha256(
                orientation_path
            ),
            "p224_weight_three_interpolation.json": sha256(weight_three_path),
            "p224_weight_four_polynomial_interpolation.json": sha256(
                weight_four_polynomial_path
            ),
            protocol_path.name: sha256(protocol_path),
            **base_hashes,
        },
        "subgroup_order": hex(order),
        "retained_training_names": prior["training_names"],
        "excluded_exposed_heldout_names": prior["heldout_names"],
        "new_training_names": list(NEW_TRAINING),
        "fresh_heldout_names": heldout_names,
        "training_names": training_names,
        "heldout_names": heldout_names,
        "fixtures": rows,
        "orientation_relations": relation_rows,
        "model": {
            "maximum_elliptic_weight": 4,
            "feature_count": len(exponents),
            "numerator_count": 6,
            "shared_denominator_count": 1,
            "homogeneous_coefficient_count": 91,
            "projective_degrees_of_freedom": 90,
            "equations_per_fixture": 6,
            "minimum_generic_training_samples": 15,
        },
        "training_evaluation_rank": evaluation_rank,
        "checks": {
            "all_coordinates_on_source_curve": True,
            "all_fixtures_in_declared_subgroup_product": True,
            "all_twenty_three_source_arguments_distinct": True,
            "all_orientation_relations_hold_on_source_scalars": True,
            "orientation_inputs_are_previously_selected": True,
            "fifteen_training_inputs_have_weight_four_feature_rank_thirteen": True,
            "previously_exposed_heldout_inputs_excluded": True,
            "fresh_heldout_inputs_excluded_from_rank_and_future_fit": True,
        },
        "new_tian_solve_count": len(rows),
        "signed_destination_fixtures_acquired": False,
        "weight_four_rational_interpolation_verified": False,
        "global_interpolation_verified": False,
        "scope": (
            "six new deterministic source inputs for a shared-denominator weight-four "
            "rung; no new Tian root, signed divisor, interpolation, exceptional-chart "
            "coverage, transpose, DLP reduction, or speed claim"
        ),
    }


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
        "--orientation",
        type=Path,
        default=ROOT / "artifacts" / "p224_interpolation_destination_orientation.json",
    )
    parser.add_argument(
        "--weight-three",
        type=Path,
        default=ROOT / "artifacts" / "p224_weight_three_interpolation.json",
    )
    parser.add_argument(
        "--weight-four-polynomial",
        type=Path,
        default=ROOT / "artifacts" / "p224_weight_four_polynomial_interpolation.json",
    )
    parser.add_argument(
        "--protocol", type=Path, default=ROOT / "WEIGHT_FOUR_RATIONAL_PROTOCOL.md"
    )
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    result = build_certificate(
        args.additive,
        args.prior_source,
        args.orientation,
        args.weight_three,
        args.weight_four_polynomial,
        args.protocol,
    )
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.out:
        args.out.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
