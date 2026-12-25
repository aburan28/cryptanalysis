#!/usr/bin/env python3
"""Build the frozen P-224 13+4 source-fixture acquisition certificate.

This module produces source arguments only.  It records nine additional
training inputs, four held-out inputs, and the exact addition graph that must
orient their future Tian divisor lifts relative to the retained signed ladder.
It does not solve a Tian system or choose a destination sign.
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


additive = load_module(
    "p224_additive_ladder", ROOT / "src" / "p224_additive_ladder.py"
)
interpolation = load_module(
    "p224_interpolation_status", ROOT / "src" / "p224_interpolation_status.py"
)
bridge = additive.bridge
ft = additive.ft


NEW_TRAINING = {
    "R": (11, 13, 17),
    "P_plus_R": (12, 15, 21),
    "Q_plus_R": (14, 18, 24),
    "two_R": (22, 26, 34),
    "P_plus_Q_plus_R": (15, 20, 28),
    "two_Q": (6, 10, 14),
    "P_plus_two_Q": (7, 12, 18),
    "two_P_plus_Q": (5, 9, 15),
    "three_P": (3, 6, 12),
}

NEW_HELDOUT = {
    "two_P_plus_R": (13, 17, 25),
    "P_plus_two_R": (23, 28, 38),
    "two_Q_plus_R": (17, 23, 31),
    "P_plus_Q_plus_two_R": (26, 33, 45),
}

ORIENTATION_RELATIONS = [
    ("P", "R", "P_plus_R", ("R", "P_plus_R")),
    ("Q", "R", "Q_plus_R", ("Q_plus_R",)),
    ("R", "R", "two_R", ("two_R",)),
    ("P_plus_Q", "R", "P_plus_Q_plus_R", ("P_plus_Q_plus_R",)),
    ("Q", "Q", "two_Q", ("two_Q",)),
    ("P_plus_Q", "Q", "P_plus_two_Q", ("P_plus_two_Q",)),
    ("two_P", "Q", "two_P_plus_Q", ("two_P_plus_Q",)),
    ("two_P", "P", "three_P", ("three_P",)),
    ("two_P", "R", "two_P_plus_R", ("two_P_plus_R",)),
    ("P", "two_R", "P_plus_two_R", ("P_plus_two_R",)),
    ("two_Q", "R", "two_Q_plus_R", ("two_Q_plus_R",)),
    (
        "P_plus_Q",
        "two_R",
        "P_plus_Q_plus_two_R",
        ("P_plus_Q_plus_two_R",),
    ),
]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def json_digest(value) -> str:
    encoded = json.dumps(value, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(encoded.encode()).hexdigest()


def determinant(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def vector_sum(left, right, modulus):
    return tuple((a + b) % modulus for a, b in zip(left, right))


def build_certificate(additive_path: Path, interpolation_path: Path):
    retained = json.loads(additive_path.read_text())
    gate = json.loads(interpolation_path.read_text())
    if retained != additive.build_fixtures():
        raise ValueError("retained additive source fixtures are not current")
    if (
        gate.get("format") != "nist-p224-symmetric-interpolation-status-v1"
        or gate.get("next_falsification_rung", {}).get(
            "required_generic_training_samples"
        )
        != 13
        or gate.get("next_falsification_rung", {}).get(
            "required_independent_heldout_samples"
        )
        != 4
    ):
        raise ValueError("unexpected interpolation gate")

    setup, target, _labels, _functions, _r2, base_hashes = bridge.load_p224()
    field = target.field
    a = setup["a"]
    b = setup["b"]
    generator = setup["generic"][0]
    order = int(setup["curve"]["n"])
    retained_rows = {row["name"]: row for row in retained["fixtures"]}
    scalar_vectors = {
        **{name: tuple(additive.CONSTRUCTION_SCALARS[name]) for name in additive.FIXTURE_ORDER},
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

    encodings = {name: bridge.encode(argument) for name, argument in arguments.items()}
    if len({json_digest(value) for value in encodings.values()}) != len(encodings):
        raise AssertionError("source fixture triples are not distinct")
    for name in additive.FIXTURE_ORDER:
        if encodings[name] != retained_rows[name]["source_argument"]:
            raise AssertionError(f"retained source fixture {name} changed")

    source_determinant = determinant(
        [scalar_vectors[name] for name in ("P", "Q", "R")]
    )
    if source_determinant % order == 0:
        raise AssertionError("P,Q,R scalar vectors are dependent modulo the subgroup order")

    selected = set(additive.FIXTURE_ORDER)
    relation_rows = []
    for left, right, result, selects in ORIENTATION_RELATIONS:
        joint_anchor = len(selects) == 2 and set(selects) == {right, result}
        inputs_ready = left in selected and (right in selected or joint_anchor)
        if not inputs_ready:
            raise AssertionError(f"orientation relation for {result} is not topological")
        if vector_sum(scalar_vectors[left], scalar_vectors[right], order) != tuple(
            value % order for value in scalar_vectors[result]
        ):
            raise AssertionError(f"source scalar relation for {result} is false")
        selected.update(selects)
        relation_rows.append(
            {
                "left": left,
                "right": right,
                "result": result,
                "selects": list(selects),
                "acceptance": "exactly one compatible destination sign assignment",
            }
        )

    training_names = list(additive.FIXTURE_ORDER) + list(NEW_TRAINING)
    heldout_names = list(NEW_HELDOUT)
    features = interpolation.weighted_basis(3)
    evaluations = [
        interpolation.evaluate_features(arguments[name], features, field)
        for name in training_names
    ]
    feature_rank = interpolation.rank(evaluations, len(features))
    if feature_rank != len(features):
        raise AssertionError("training source fixtures do not span the weight-three basis")

    rows = []
    for name in list(NEW_TRAINING) + list(NEW_HELDOUT):
        encoded = encodings[name]
        rows.append(
            {
                "name": name,
                "role": "training" if name in NEW_TRAINING else "heldout",
                "construction_scalars": list(scalar_vectors[name]),
                "source_argument": encoded,
                "source_argument_sha256": json_digest(encoded),
                "map_evaluator_input": "source_argument coordinates only",
            }
        )

    return {
        "format": "nist-p224-interpolation-source-fixtures-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "input_sha256": {
            "p224_additive_source_fixtures.json": sha256(additive_path),
            "p224_interpolation_status.json": sha256(interpolation_path),
            **base_hashes,
        },
        "subgroup_order": hex(order),
        "retained_training_names": list(additive.FIXTURE_ORDER),
        "new_training_names": list(NEW_TRAINING),
        "heldout_names": heldout_names,
        "training_names": training_names,
        "source_basis": {
            "names": ["P", "Q", "R"],
            "scalar_vectors": [list(scalar_vectors[name]) for name in ("P", "Q", "R")],
            "integer_determinant": source_determinant,
            "determinant_nonzero_mod_subgroup_order": True,
        },
        "fixtures": rows,
        "orientation_relations": relation_rows,
        "checks": {
            "all_coordinates_on_source_curve": True,
            "all_fixtures_in_declared_subgroup_product": True,
            "all_seventeen_source_arguments_distinct": True,
            "P_Q_R_independent_mod_subgroup_order": True,
            "all_orientation_relations_hold_on_source_scalars": True,
            "orientation_relations_are_topologically_ordered": True,
            "thirteen_training_inputs_have_weight_three_feature_rank_seven": True,
            "heldout_inputs_excluded_from_rank_and_future_fit": True,
        },
        "weight_three_feature_count": len(features),
        "training_evaluation_rank": feature_rank,
        "new_tian_solve_count": len(rows),
        "signed_destination_fixtures_acquired": False,
        "weight_three_interpolation_verified": False,
        "global_interpolation_verified": False,
        "scope": (
            "17 deterministic source inputs and a sign-orientation graph; no new Tian "
            "root, signed destination divisor, interpolation, exceptional-chart coverage, "
            "transpose, DLP reduction, or speed claim"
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
        "--interpolation",
        type=Path,
        default=ROOT / "artifacts" / "p224_interpolation_status.json",
    )
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    encoded = json.dumps(
        build_certificate(args.additive, args.interpolation), indent=2, sort_keys=True
    ) + "\n"
    if args.out:
        args.out.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
