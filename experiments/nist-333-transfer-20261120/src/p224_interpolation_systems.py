#!/usr/bin/env python3
"""Emit exact Tian systems for the frozen P-224 13-fixture acquisition batch."""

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
groebner = additive.groebner
lift = additive.lift
bridge = additive.bridge


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_new_rows(source_path: Path, target_field, additive_path: Path, gate_path: Path):
    payload = json.loads(source_path.read_text())
    if (
        payload.get("format") != "nist-p224-interpolation-source-fixtures-v1"
        or payload.get("curve") != "P-224"
        or payload.get("input_sha256", {}).get("p224_additive_source_fixtures.json")
        != sha256(additive_path)
        or payload.get("input_sha256", {}).get("p224_interpolation_status.json")
        != sha256(gate_path)
        or payload.get("training_evaluation_rank") != 7
        or not all(payload.get("checks", {}).values())
    ):
        raise ValueError("unqualified interpolation source-fixture artifact")
    expected = list(fixtures.NEW_TRAINING) + list(fixtures.NEW_HELDOUT)
    rows = payload.get("fixtures", [])
    if [row.get("name") for row in rows] != expected:
        raise ValueError("interpolation source fixtures have the wrong order")
    result = {}
    for row in rows:
        encoded = row.get("source_argument")
        if row.get("source_argument_sha256") != fixtures.json_digest(encoded):
            raise ValueError("interpolation source argument digest mismatch")
        result[row["name"]] = (row, additive.decode_argument(encoded, target_field))
    return payload, result


def build_contexts(
    bridge_path: Path,
    additive_path: Path,
    gate_path: Path,
    source_path: Path,
    names=None,
):
    shared = additive.build_system_contexts(
        bridge_path, additive_path, context_names=()
    )
    source_json, rows = load_new_rows(
        source_path, shared["target"].field, additive_path, gate_path
    )
    contexts = {}
    requested = list(names) if names is not None else (
        list(fixtures.NEW_TRAINING) + list(fixtures.NEW_HELDOUT)
    )
    unknown = set(requested) - set(rows)
    if unknown or len(set(requested)) != len(requested):
        raise ValueError(f"invalid interpolation context request: {sorted(unknown)}")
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
            "argument": argument,
            "source_kummer": source_kummer,
            "source_image": source_image,
            "pivot": pivot,
            "normalized_good_image": normalized,
            "equations": equations,
        }
    return shared, source_json, contexts


def emit_systems(
    bridge_path: Path,
    additive_path: Path,
    gate_path: Path,
    source_path: Path,
    protocol_path: Path,
    run_dir: Path,
    metadata_out: Path,
    progress=None,
):
    report = progress or (lambda _message: None)
    shared, source_json, contexts = build_contexts(
        bridge_path, additive_path, gate_path, source_path
    )
    run_dir.mkdir(parents=True, exist_ok=True)
    model = groebner.PrimitiveModel(shared["target"].field)
    rows = []
    for index, name in enumerate(
        list(fixtures.NEW_TRAINING) + list(fixtures.NEW_HELDOUT), 1
    ):
        slug = name.lower()
        script_path = run_dir / f"{slug}.jl"
        basis_path = run_dir / f"{slug}.basis.txt"
        gb_log_path = run_dir / f"{slug}.gb.log"
        roots_log_path = run_dir / f"{slug}.roots.log"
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
                "groebner_log": gb_log_path.name,
                "roots_log": roots_log_path.name,
            }
        )
        report(f"emitted {index}/13 {name}")
    result = {
        "format": "nist-p224-interpolation-tian-systems-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "bridge_sha256": sha256(bridge_path),
        "additive_fixtures_sha256": sha256(additive_path),
        "interpolation_gate_sha256": sha256(gate_path),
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
            "13 exact coordinate-input Tian systems and exporter controls; no new "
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
        "--gate",
        type=Path,
        default=ROOT / "artifacts" / "p224_interpolation_status.json",
    )
    parser.add_argument(
        "--fixtures",
        type=Path,
        default=ROOT / "artifacts" / "p224_interpolation_source_fixtures.json",
    )
    parser.add_argument(
        "--protocol", type=Path, default=ROOT / "INTERPOLATION_FIXTURE_PROTOCOL.md"
    )
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = emit_systems(
        args.bridge,
        args.additive,
        args.gate,
        args.fixtures,
        args.protocol,
        args.run_dir,
        args.out,
        progress=lambda message: print(message, flush=True),
    )
    print(json.dumps({"system_count": len(result["systems"])}, sort_keys=True))


if __name__ == "__main__":
    main()
