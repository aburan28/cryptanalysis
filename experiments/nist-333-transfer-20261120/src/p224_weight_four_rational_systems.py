#!/usr/bin/env python3
"""Emit the six Tian systems for the weight-four shared-denominator rung."""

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
    "p224_weight_four_rational_fixtures",
    ROOT / "src" / "p224_weight_four_rational_fixtures.py",
)
additive = fixtures.additive
groebner = additive.groebner
lift = additive.lift
bridge = additive.bridge


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_new_rows(
    source_path: Path,
    target_field,
    additive_path: Path,
    prior_source_path: Path,
    orientation_path: Path,
    weight_three_path: Path,
    weight_four_polynomial_path: Path,
    protocol_path: Path,
):
    payload = json.loads(source_path.read_text())
    expected_hashes = {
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
    }
    if (
        payload.get("format")
        != "nist-p224-weight-four-rational-source-fixtures-v1"
        or payload.get("curve") != "P-224"
        or any(
            payload.get("input_sha256", {}).get(name) != digest
            for name, digest in expected_hashes.items()
        )
        or payload.get("training_evaluation_rank") != 13
        or not all(payload.get("checks", {}).values())
    ):
        raise ValueError("unqualified weight-four rational source fixtures")
    expected = list(fixtures.NEW_TRAINING) + list(fixtures.NEW_HELDOUT)
    rows = payload.get("fixtures", [])
    if [row.get("name") for row in rows] != expected:
        raise ValueError("weight-four rational source fixtures have the wrong order")
    result = {}
    for row in rows:
        encoded = row.get("source_argument")
        if row.get("source_argument_sha256") != fixtures.fixtures.json_digest(
            encoded
        ):
            raise ValueError("weight-four rational source argument digest mismatch")
        result[row["name"]] = (
            row,
            additive.decode_argument(encoded, target_field),
        )
    return payload, result


def build_contexts(
    bridge_path: Path,
    additive_path: Path,
    prior_source_path: Path,
    orientation_path: Path,
    weight_three_path: Path,
    weight_four_polynomial_path: Path,
    protocol_path: Path,
    source_path: Path,
    names=None,
):
    shared = additive.build_system_contexts(
        bridge_path, additive_path, context_names=()
    )
    source_json, rows = load_new_rows(
        source_path,
        shared["target"].field,
        additive_path,
        prior_source_path,
        orientation_path,
        weight_three_path,
        weight_four_polynomial_path,
        protocol_path,
    )
    contexts = {}
    requested = (
        list(names)
        if names is not None
        else list(fixtures.NEW_TRAINING) + list(fixtures.NEW_HELDOUT)
    )
    unknown = set(requested) - set(rows)
    if unknown or len(set(requested)) != len(requested):
        raise ValueError(f"invalid weight-four rational context request: {sorted(unknown)}")
    for name in requested:
        row, argument = rows[name]
        source_kummer = lift.source_kummer(
            shared["engine"], shared["quotient"], shared["theta_null"], argument
        )
        source_image = bridge.apply_bridge(
            shared["matrix"], source_kummer, shared["target"].field
        )
        pivot, normalized, equations = shared["system"].equations(source_image)
        contexts[name] = {
            "fixture": row,
            "source_kummer": source_kummer,
            "source_image": source_image,
            "normalized_good_image": normalized,
            "pivot": pivot,
            "equations": equations,
        }
    return shared, source_json, contexts


def emit_systems(
    bridge_path: Path,
    additive_path: Path,
    prior_source_path: Path,
    orientation_path: Path,
    weight_three_path: Path,
    weight_four_polynomial_path: Path,
    protocol_path: Path,
    source_path: Path,
    run_dir: Path,
    metadata_out: Path,
    progress=None,
):
    report = progress or (lambda _message: None)
    shared, source_json, contexts = build_contexts(
        bridge_path,
        additive_path,
        prior_source_path,
        orientation_path,
        weight_three_path,
        weight_four_polynomial_path,
        protocol_path,
        source_path,
    )
    run_dir.mkdir(parents=True, exist_ok=True)
    model = groebner.PrimitiveModel(shared["target"].field)
    rows = []
    order = list(fixtures.NEW_TRAINING) + list(fixtures.NEW_HELDOUT)
    for index, name in enumerate(order, 1):
        slug = name.lower()
        script_path = run_dir / f"{slug}.jl"
        basis_path = run_dir / f"{slug}.basis.txt"
        context = contexts[name]
        script_path.write_text(
            groebner.render_julia(
                context["equations"],
                shared["control_equations"],
                shared["control_values"],
                model,
                basis_path,
            )
        )
        rows.append(
            {
                "name": name,
                "role": context["fixture"]["role"],
                "source_argument_sha256": context["fixture"][
                    "source_argument_sha256"
                ],
                "source_kummer": bridge.encode(context["source_kummer"]),
                "normalized_good_image": bridge.encode(
                    context["normalized_good_image"]
                ),
                "pivot": context["pivot"],
                "system_sha256": lift.canonical_digest(context["equations"]),
                "equation_term_counts": [
                    len(polynomial.terms) for polynomial in context["equations"]
                ],
                "julia_script": script_path.name,
                "julia_script_sha256": sha256(script_path),
                "basis": basis_path.name,
                "groebner_log": f"{slug}.gb.log",
                "roots_log": f"{slug}.roots.log",
            }
        )
        report(f"emitted {index}/{len(order)} {name}")
    result = {
        "format": "nist-p224-weight-four-rational-tian-systems-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "bridge_sha256": sha256(bridge_path),
        "additive_fixtures_sha256": sha256(additive_path),
        "source_fixtures_sha256": sha256(source_path),
        "protocol_sha256": sha256(protocol_path),
        "input_sha256": shared["hashes"],
        "control_support_indices": shared["control_indices"],
        "control_system_sha256": lift.canonical_digest(
            shared["control_equations"]
        ),
        "backend": {
            "julia": "1.11.7",
            "nemo": "0.57.2",
            "groebner": "0.10.12",
            "coefficient_field": "F_(p^6)",
            "monomial_order": "degrevlex",
        },
        "training_names": source_json["training_names"],
        "heldout_names": source_json["heldout_names"],
        "systems": rows,
        "all_systems_solved": False,
        "signed_destination_fixtures_acquired": False,
        "scope": (
            "six exact coordinate-input Tian systems and exporter controls; no new "
            "Groebner basis, root, signed divisor, interpolation, transpose, DLP "
            "reduction, or speed claim"
        ),
    }
    metadata_out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    return result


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
    parser.add_argument(
        "--fixtures",
        type=Path,
        default=ROOT
        / "artifacts"
        / "p224_weight_four_rational_source_fixtures.json",
    )
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = emit_systems(
        args.bridge,
        args.additive,
        args.prior_source,
        args.orientation,
        args.weight_three,
        args.weight_four_polynomial,
        args.protocol,
        args.fixtures,
        args.run_dir,
        args.out,
        progress=lambda message: print(message, flush=True),
    )
    print(json.dumps({"system_count": len(result["systems"])}, sort_keys=True))


if __name__ == "__main__":
    main()
