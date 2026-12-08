#!/usr/bin/env python3
"""Build exact source fixtures and signed Tian lifts for a P-224 additive ladder.

The existing retained lift uses one source product point.  This module extends
the same hash-bound destination bridge to four coordinate-input fixtures
``P``, ``Q``, ``P+Q`` and ``2P``.  Fixture scalars are recorded only as a
transparent construction recipe; every map evaluation decodes and consumes
the retained source coordinates.

The expensive coefficient-field Groebner calculation remains an external,
checkpointed step.  ``emit`` writes one Julia program per fixture.  ``import``
then checks all twelve extracted roots against the original eleven equations,
groups them into two six-permutation divisor orbits, and retains one exact
representative of each orbit for the destination group-law verifier.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import re
import sys
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_signed_root_groebner", ROOT / "src" / "p224_signed_root_groebner.py"
)
groebner = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["p224_signed_root_groebner"] = groebner
SPEC.loader.exec_module(groebner)
lift = groebner.lift
bridge = lift.bridge
ft = bridge.ft


FIXTURE_ORDER = ("P", "Q", "P_plus_Q", "two_P")
FIXTURE_SLUGS = {
    "P": "p",
    "Q": "q",
    "P_plus_Q": "p_plus_q",
    "two_P": "two_p",
}
CONSTRUCTION_SCALARS = {
    "P": (1, 2, 4),
    "Q": (3, 5, 7),
    "P_plus_Q": (4, 7, 11),
    "two_P": (2, 4, 8),
}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def json_digest(value) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode()).hexdigest()


def decode_argument(encoded, field):
    if not isinstance(encoded, list) or len(encoded) != 3:
        raise ValueError("source argument must contain three elliptic-curve points")
    result = []
    for point in encoded:
        if point is None:
            result.append(None)
            continue
        if not isinstance(point, list) or len(point) != 2:
            raise ValueError("malformed source elliptic-curve point")
        result.append(tuple(bridge.decode_p224(coordinate, field) for coordinate in point))
    return tuple(result)


def build_fixtures():
    setup, target, _labels, _functions, _r2, hashes = bridge.load_p224()
    field = setup["field"]
    a = setup["a"]
    b = setup["b"]
    generator = setup["generic"][0]
    order = int(setup["curve"]["n"])

    arguments = {
        name: tuple(
            ft.nist.ec_mul(scalar, generator, a[index])
            for index, scalar in enumerate(scalars)
        )
        for name, scalars in CONSTRUCTION_SCALARS.items()
    }
    for name, argument in arguments.items():
        if any(point is None for point in argument):
            raise AssertionError(f"{name} contains the identity coordinate")
        for index, point in enumerate(argument):
            if not ft.nist.point_on_curve(point, a[index], b[index]):
                raise AssertionError(f"{name} coordinate {index} is off the source curve")

    sum_argument = ft.add_product(arguments["P"], arguments["Q"], a)
    doubled_argument = ft.scalar_product(2, arguments["P"], a)
    if sum_argument != arguments["P_plus_Q"]:
        raise AssertionError("coordinate construction does not satisfy P+Q")
    if doubled_argument != arguments["two_P"]:
        raise AssertionError("coordinate construction does not satisfy 2P")
    if ft.scalar_product(order, arguments["P"], a) != (None, None, None):
        raise AssertionError("P is not in the declared NIST subgroup product")
    if ft.scalar_product(order, arguments["Q"], a) != (None, None, None):
        raise AssertionError("Q is not in the declared NIST subgroup product")

    p_vector = CONSTRUCTION_SCALARS["P"]
    q_vector = CONSTRUCTION_SCALARS["Q"]
    minors = [
        (p_vector[i] * q_vector[j] - p_vector[j] * q_vector[i]) % order
        for i in range(3)
        for j in range(i + 1, 3)
    ]
    if not any(minors):
        raise AssertionError("P and Q construction vectors are scalar dependent")

    rows = []
    for name in FIXTURE_ORDER:
        encoded = bridge.encode(arguments[name])
        rows.append(
            {
                "name": name,
                "construction_scalars": list(CONSTRUCTION_SCALARS[name]),
                "source_argument": encoded,
                "source_argument_sha256": json_digest(encoded),
                "map_evaluator_input": "source_argument coordinates only",
            }
        )
    return {
        "format": "nist-p224-additive-source-fixtures-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "input_sha256": hashes,
        "source_group": "E(P-224)^3 over the retained F_(p^6) coefficient field",
        "subgroup_order": hex(order),
        "fixture_construction": {
            "generator": bridge.encode(generator),
            "scalar_vectors_recorded": True,
            "scalars_available_to_map_evaluator": False,
        },
        "fixtures": rows,
        "checks": {
            "all_coordinates_on_source_curve": True,
            "P_and_Q_independent_as_product_subgroup_vectors": True,
            "P_plus_Q_coordinate_identity": True,
            "two_P_coordinate_identity": True,
            "P_and_Q_in_declared_subgroup_product": True,
        },
        "scope": (
            "four exact coordinate-input source fixtures and source group identities; "
            "no destination lift, additivity, transpose, DLP, or speedup"
        ),
    }


def load_fixture_rows(path: Path, target_field, expected_hashes):
    payload = json.loads(path.read_text())
    if (
        payload.get("format") != "nist-p224-additive-source-fixtures-v1"
        or payload.get("curve") != "P-224"
        or payload.get("input_sha256") != expected_hashes
    ):
        raise ValueError("unqualified P-224 additive fixture artifact")
    rows = payload.get("fixtures", [])
    if [row.get("name") for row in rows] != list(FIXTURE_ORDER):
        raise ValueError("additive fixtures have the wrong names or order")
    result = {}
    for row in rows:
        encoded = row.get("source_argument")
        if row.get("source_argument_sha256") != json_digest(encoded):
            raise ValueError("source argument digest mismatch")
        if row.get("map_evaluator_input") != "source_argument coordinates only":
            raise ValueError("source fixture does not declare coordinate-only evaluation")
        result[row["name"]] = (row, decode_argument(encoded, target_field))
    return payload, result


def build_system_contexts(
    bridge_path: Path, fixtures_path: Path, context_names=None
):
    bridge_json = json.loads(bridge_path.read_text())
    if (
        bridge_json.get("format") != "nist-p224-destination-weil-bridge-v1"
        or bridge_json.get("curve") != "P-224"
        or bridge_json.get("fit_rank") != 8
        or bridge_json.get("row_point_source") != "generic-quartic-points-v1"
    ):
        raise ValueError("expected the accepted generic-point P-224 bridge")
    setup, target, labels, functions, r2, base_hashes = bridge.load_p224()
    fixture_json, fixture_rows = load_fixture_rows(
        fixtures_path, target.field, base_hashes
    )
    system = lift.LiftSystem(target, labels, functions, r2)
    engine = ft.P224ThetaEngine(setup)
    quotient = engine.quotient_theta_data()
    theta_null = lift.decode_vector(bridge_json["theta_null"], target.field)
    matrix = [lift.decode_vector(row, target.field) for row in bridge_json["good_from_kummer"]]

    points, generic_sha256 = bridge.load_p224_generic_points(target, base_hashes)
    hashes = dict(base_hashes)
    hashes["p224_generic_quartic_points.json"] = generic_sha256
    if bridge_json.get("input_sha256") != hashes:
        raise ValueError("P-224 bridge input hashes changed")
    control_indices = bridge_json["heldout"][0]["support_indices"]
    control_points = [points[index] for index in control_indices]
    control_image = bridge.good_values(control_points, r2, labels, functions, target.field)
    control_pivot, _, control_equations = system.equations(control_image)
    control_values = [coordinate for point in control_points for coordinate in point[:2]] + [target.field.zero]
    omega = system.omega.evaluate(control_values)
    control_values[6] = (system.h[control_pivot].evaluate(control_values) * omega).inverse()
    lift.require_exact_root(control_equations, control_values)

    requested = FIXTURE_ORDER if context_names is None else tuple(context_names)
    unknown = set(requested) - set(FIXTURE_ORDER)
    if unknown or len(set(requested)) != len(requested):
        raise ValueError(f"invalid additive context request: {sorted(unknown)}")
    contexts = {}
    for name in requested:
        fixture_row, argument = fixture_rows[name]
        source_kummer = lift.source_kummer(engine, quotient, theta_null, argument)
        source_image = bridge.apply_bridge(matrix, source_kummer, target.field)
        pivot, normalized, equations = system.equations(source_image)
        contexts[name] = {
            "fixture": fixture_row,
            "argument": argument,
            "source_kummer": source_kummer,
            "source_image": source_image,
            "pivot": pivot,
            "normalized_good_image": normalized,
            "equations": equations,
        }
    return {
        "bridge_json": bridge_json,
        "fixture_json": fixture_json,
        "setup": setup,
        "target": target,
        "labels": labels,
        "functions": functions,
        "r2": r2,
        "hashes": hashes,
        "system": system,
        "engine": engine,
        "quotient": quotient,
        "theta_null": theta_null,
        "matrix": matrix,
        "control_indices": control_indices,
        "control_equations": control_equations,
        "control_values": control_values,
        "contexts": contexts,
    }


def emit_systems(bridge_path: Path, fixtures_path: Path, run_dir: Path, metadata_out: Path):
    shared = build_system_contexts(bridge_path, fixtures_path)
    run_dir.mkdir(parents=True, exist_ok=True)
    model = groebner.PrimitiveModel(shared["target"].field)
    rows = []
    for name in FIXTURE_ORDER:
        slug = FIXTURE_SLUGS[name]
        script_path = run_dir / f"{slug}.jl"
        basis_path = run_dir / f"{slug}.basis.txt"
        gb_log_path = run_dir / f"{slug}.gb.log"
        roots_log_path = run_dir / f"{slug}.roots.log"
        context = shared["contexts"][name]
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
                "source_argument_sha256": context["fixture"]["source_argument_sha256"],
                "source_kummer": bridge.encode(context["source_kummer"]),
                "normalized_good_image": bridge.encode(context["normalized_good_image"]),
                "pivot": context["pivot"],
                "system_sha256": lift.canonical_digest(context["equations"]),
                "equation_term_counts": [len(polynomial.terms) for polynomial in context["equations"]],
                "julia_script": script_path.name,
                "julia_script_sha256": sha256(script_path),
                "basis": basis_path.name,
                "groebner_log": gb_log_path.name,
                "roots_log": roots_log_path.name,
            }
        )
    result = {
        "format": "nist-p224-additive-tian-systems-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "bridge_sha256": sha256(bridge_path),
        "fixtures_sha256": sha256(fixtures_path),
        "input_sha256": shared["hashes"],
        "control_support_indices": shared["control_indices"],
        "control_system_sha256": lift.canonical_digest(shared["control_equations"]),
        "backend": {
            "julia": "1.11.7",
            "nemo": "0.57.2",
            "groebner": "0.10.12",
            "coefficient_field": "F_(p^6)",
            "monomial_order": "degrevlex",
        },
        "systems": rows,
        "scope": (
            "four coordinate-input Tian systems and exact exporter controls; "
            "Groebner bases, roots, signed orientations, and additivity remain open"
        ),
    }
    metadata_out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    return result


def parse_transcript(path: Path):
    lines = path.read_text().splitlines()
    try:
        modulus_line = lines[lines.index("__ROOT_FIELD_MODULUS__") + 1]
        root_count = int(lines[lines.index("__ROOT_COUNT__") + 1])
    except (ValueError, IndexError) as error:
        raise ValueError("incomplete root-extraction transcript") from error
    modulus = [[int(coefficient) for coefficient in value.split(",")] for value in modulus_line.split(";")]
    roots = []
    for line in lines:
        match = re.fullmatch(r"ROOT\[(\d+)\]=(.*)", line)
        if not match:
            continue
        if int(match.group(1)) != len(roots) + 1:
            raise ValueError("nonconsecutive extracted-root indices")
        values = [[int(coefficient) for coefficient in value.split(",")] for value in match.group(2).split(";")]
        if len(values) != 7 or any(len(value) != 12 for value in values):
            raise ValueError("invalid extracted-root coefficient dimensions")
        roots.append(values)
    if root_count != len(roots) or root_count != 12:
        raise ValueError("unexpected extracted-root count")
    return modulus, roots


def decode_primitive_roots(target, modulus, primitive_roots):
    model = groebner.PrimitiveModel(target.field)
    if len(modulus) != 3 or any(len(value) != 6 for value in modulus) or modulus[2] != [1, 0, 0, 0, 0, 0]:
        raise ValueError("invalid monic quadratic root-field modulus")
    q0, q1 = model.decode(modulus[0]), model.decode(modulus[1])
    radicand = q1 * q1 / 4 - q0
    extension = ft.nist.QuadContext(target.field, radicand)
    roots = []
    for primitive_root in primitive_roots:
        roots.append(
            [
                extension.e(
                    model.decode(coefficients[:6]) - model.decode(coefficients[6:]) * q1 / 2,
                    model.decode(coefficients[6:]),
                )
                for coefficients in primitive_root
            ]
        )
    return model, q0, q1, radicand, extension, roots


def import_roots(bridge_path: Path, fixtures_path: Path, metadata_path: Path, run_dir: Path, out_dir: Path):
    metadata = json.loads(metadata_path.read_text())
    if (
        metadata.get("format") != "nist-p224-additive-tian-systems-v1"
        or metadata.get("bridge_sha256") != sha256(bridge_path)
        or metadata.get("fixtures_sha256") != sha256(fixtures_path)
    ):
        raise ValueError("unqualified additive Tian-system metadata")
    shared = build_system_contexts(bridge_path, fixtures_path)
    metadata_rows = {row["name"]: row for row in metadata.get("systems", [])}
    if set(metadata_rows) != set(FIXTURE_ORDER):
        raise ValueError("additive system metadata omits a fixture")
    out_dir.mkdir(parents=True, exist_ok=True)
    theta = bridge.normalized_theta_constants(shared["engine"], shared["quotient"])
    even = bridge.EvenKummer(shared["target"], theta)
    outputs = {}
    for name in FIXTURE_ORDER:
        row = metadata_rows[name]
        context = shared["contexts"][name]
        if (
            row.get("source_argument_sha256") != context["fixture"]["source_argument_sha256"]
            or row.get("system_sha256") != lift.canonical_digest(context["equations"])
            or row.get("source_kummer") != bridge.encode(context["source_kummer"])
        ):
            raise ValueError(f"{name} system metadata does not replay")
        script_path = run_dir / row["julia_script"]
        basis_path = run_dir / row["basis"]
        gb_log_path = run_dir / row["groebner_log"]
        roots_log_path = run_dir / row["roots_log"]
        if sha256(script_path) != row["julia_script_sha256"]:
            raise ValueError(f"{name} Julia exporter changed")
        gb_text = gb_log_path.read_text()
        if "__CONTROL_OK__" not in gb_text or "__GB_END__" not in gb_text or not basis_path.read_text().strip():
            raise ValueError(f"{name} Groebner transcript is incomplete")
        modulus, primitive_roots = parse_transcript(roots_log_path)
        model, q0, q1, radicand, extension, roots = decode_primitive_roots(
            shared["target"], modulus, primitive_roots
        )
        extension_target = lift.lift_target_field(shared["target"], extension)
        extension_r2 = extension.e(shared["r2"])
        extension_functions = [[extension.e(coefficient) for coefficient in function] for function in shared["functions"]]
        divisor_rows = {}
        root_hashes = []
        for root_index, values in enumerate(roots, 1):
            lift.require_exact_root(context["equations"], values, extension)
            encoded_root = bridge.encode(values)
            root_hashes.append(json_digest(encoded_root))
            points = [(values[2 * index], values[2 * index + 1], extension.one) for index in range(3)]
            evaluation_divisor = bridge.divisor_from_points(points, extension_target)
            divisor = bridge.Divisor(
                tuple(lift.descend_quadratic_value(value) for value in evaluation_divisor.u),
                tuple(lift.descend_quadratic_value(value) for value in evaluation_divisor.v),
            )
            shared["target"].check(divisor, 3)
            destination_kummer = even.coordinates(even.values(divisor))
            if not bridge.projective_equal(destination_kummer, context["source_kummer"]):
                raise ValueError(f"{name} extracted root does not recover the Kummer image")
            good_extension = bridge.good_values(
                points, extension_r2, shared["labels"], extension_functions, extension
            )
            good = [lift.descend_quadratic_value(value) for value in good_extension]
            if not bridge.projective_equal(good, context["source_image"]):
                raise ValueError(f"{name} extracted root does not recover the good image")
            encoded_divisor = bridge.encode_divisor(divisor)
            digest = json_digest(encoded_divisor)
            divisor_rows.setdefault(
                digest,
                {
                    "divisor_sha256": digest,
                    "ordered_root_indices": [],
                    "representative_root_index": root_index,
                    "representative_values": encoded_root,
                    "representative_divisor": encoded_divisor,
                },
            )["ordered_root_indices"].append(root_index)
        counts = Counter({digest: len(value["ordered_root_indices"]) for digest, value in divisor_rows.items()})
        if sorted(counts.values()) != [6, 6]:
            raise AssertionError(f"{name} roots are not two six-permutation divisor orbits")
        artifact = {
            "format": "nist-p224-additive-tian-roots-v1",
            "curve": "P-224",
            "fixture": name,
            "standing": "producer-unverified",
            "bridge_sha256": sha256(bridge_path),
            "fixtures_sha256": sha256(fixtures_path),
            "systems_sha256": sha256(metadata_path),
            "source_argument_sha256": context["fixture"]["source_argument_sha256"],
            "system_sha256": lift.canonical_digest(context["equations"]),
            "julia_script_sha256": sha256(script_path),
            "basis_sha256": sha256(basis_path),
            "groebner_log_sha256": sha256(gb_log_path),
            "root_extraction_log_sha256": sha256(roots_log_path),
            "root_field": {
                "format": "quadratic-over-p224-fp6-v1",
                "modulus_low_to_high": bridge.encode([q0, q1, shared["target"].field.one]),
                "depressed_radicand": bridge.encode(radicand),
            },
            "quotient_dimension": 12,
            "root_count": 12,
            "root_sha256": root_hashes,
            "divisor_orbits": sorted(divisor_rows.values(), key=lambda value: value["divisor_sha256"]),
            "checks": {
                "all_original_equations_zero": True,
                "all_curve_incidence_checks_pass": True,
                "all_divisors_descend_to_coefficient_field": True,
                "all_good_images_reencoded": True,
                "all_destination_kummer_images_reencoded": True,
                "two_six_permutation_orbits": True,
            },
            "scope": (
                "two exact signed divisor candidates for one coordinate-input fixture; "
                "destination group orientation and additive relations remain separate"
            ),
        }
        output_path = out_dir / f"p224_additive_root_{FIXTURE_SLUGS[name]}.json"
        output_path.write_text(json.dumps(artifact, indent=2, sort_keys=True) + "\n")
        outputs[name] = {"path": str(output_path), "sha256": sha256(output_path)}
    return outputs


def main():
    parser = argparse.ArgumentParser()
    subparsers = parser.add_subparsers(dest="command", required=True)

    fixture_parser = subparsers.add_parser("fixtures")
    fixture_parser.add_argument("--out", type=Path, required=True)

    emit_parser = subparsers.add_parser("emit")
    emit_parser.add_argument("--bridge", type=Path, required=True)
    emit_parser.add_argument("--fixtures", type=Path, required=True)
    emit_parser.add_argument("--run-dir", type=Path, required=True)
    emit_parser.add_argument("--metadata-out", type=Path, required=True)

    import_parser = subparsers.add_parser("import")
    import_parser.add_argument("--bridge", type=Path, required=True)
    import_parser.add_argument("--fixtures", type=Path, required=True)
    import_parser.add_argument("--metadata", type=Path, required=True)
    import_parser.add_argument("--run-dir", type=Path, required=True)
    import_parser.add_argument("--out-dir", type=Path, required=True)

    args = parser.parse_args()
    if args.command == "fixtures":
        result = build_fixtures()
        args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    elif args.command == "emit":
        result = emit_systems(args.bridge, args.fixtures, args.run_dir, args.metadata_out)
        print(json.dumps(result, indent=2, sort_keys=True))
    else:
        print(
            json.dumps(
                import_roots(args.bridge, args.fixtures, args.metadata, args.run_dir, args.out_dir),
                indent=2,
                sort_keys=True,
            )
        )


if __name__ == "__main__":
    main()
