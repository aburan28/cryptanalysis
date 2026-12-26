#!/usr/bin/env python3
"""Import and replay exact roots for the frozen P-224 interpolation batch.

This importer is intentionally incremental: a completed fixture may be
verified and retained while later Groebner solves are still running.  Each
accepted transcript must contain the exporter control marker, a complete
basis marker, and twelve quotient-algebra roots.  Every root is replayed
through the original eleven equations, curve incidence, quadratic descent,
the good-function image, and the destination Kummer image before either
six-permutation divisor orbit is retained.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import re
import sys
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).parents[1]


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


systems = load_module(
    "p224_interpolation_systems", ROOT / "src" / "p224_interpolation_systems.py"
)
fixtures = systems.fixtures
additive = systems.additive
lift = systems.lift
bridge = systems.bridge

FIXTURE_ORDER = tuple(fixtures.NEW_TRAINING) + tuple(fixtures.NEW_HELDOUT)


def parse_transcript(path: Path):
    lines = path.read_text().splitlines()
    try:
        quotient_dimension = int(lines[lines.index("__QUOTIENT_DIMENSION__") + 1])
        root_count = int(lines[lines.index("__ROOT_COUNT__") + 1])
    except (ValueError, IndexError) as error:
        raise ValueError("incomplete root-extraction transcript") from error
    if quotient_dimension != 12 or root_count != 12:
        raise ValueError("unexpected quotient dimension or root count")
    if "__ROOT_FIELD_MODULUS__" in lines:
        try:
            degree = int(
                lines[
                    lines.index("__ROOT_FIELD_DEGREE_OVER_COEFFICIENT_FIELD__")
                    + 1
                ]
            )
            modulus_line = lines[lines.index("__ROOT_FIELD_MODULUS__") + 1]
        except (ValueError, IndexError) as error:
            raise ValueError("incomplete root-field transcript") from error
        if degree not in (2, 3):
            raise ValueError(f"unsupported root-field degree {degree}")
        modulus = [
            [int(coefficient) for coefficient in value.split(",")]
            for value in modulus_line.split(";")
        ]
        if len(modulus) != degree + 1 or any(
            len(value) != 6 for value in modulus
        ):
            raise ValueError("invalid extracted root-field modulus")
        primitive_roots = []
        for line in lines:
            match = re.fullmatch(r"ROOT\[(\d+)\]=(.*)", line)
            if not match:
                continue
            if int(match.group(1)) != len(primitive_roots) + 1:
                raise ValueError("nonconsecutive extracted-root indices")
            values = [
                [int(coefficient) for coefficient in value.split(",")]
                for value in match.group(2).split(";")
            ]
            if len(values) != 7 or any(
                len(value) != 6 * degree for value in values
            ):
                raise ValueError("invalid extension-field extracted-root dimensions")
            primitive_roots.append(values)
        if len(primitive_roots) != root_count:
            raise ValueError("unexpected extracted-root count")
        return ("quadratic" if degree == 2 else "cubic"), modulus, primitive_roots

    primitive_roots = []
    for line in lines:
        match = re.fullmatch(r"ROOT\[(\d+)\]=(.*)", line)
        if not match:
            continue
        if int(match.group(1)) != len(primitive_roots) + 1:
            raise ValueError("nonconsecutive extracted-root indices")
        values = [
            [int(coefficient) for coefficient in value.split(",")]
            for value in match.group(2).split(";")
        ]
        if len(values) != 7 or any(len(value) != 6 for value in values):
            raise ValueError("invalid coefficient-field extracted-root dimensions")
        primitive_roots.append(values)
    if len(primitive_roots) != root_count:
        raise ValueError("unexpected extracted-root count")
    return "coefficient", None, primitive_roots


def decode_roots(target, field_kind, modulus, primitive_roots):
    if field_kind == "quadratic":
        model, q0, q1, radicand, extension, decoded = (
            additive.decode_primitive_roots(target, modulus, primitive_roots)
        )
        return {
            "model": model,
            "field": extension,
            "roots": decoded,
            "root_field": {
                "format": "quadratic-over-p224-fp6-v1",
                "modulus_low_to_high": bridge.encode(
                    [q0, q1, target.field.one]
                ),
                "depressed_radicand": bridge.encode(radicand),
            },
            "quadratic": True,
            "extension_degree": 2,
        }
    if field_kind == "cubic":
        model = systems.groebner.PrimitiveModel(target.field)
        if (
            modulus is None
            or len(modulus) != 4
            or any(len(value) != 6 for value in modulus)
        ):
            raise ValueError("invalid cubic root-field modulus")
        decoded_modulus = [model.decode(coefficients) for coefficients in modulus]
        if decoded_modulus[-1] != target.field.one:
            raise ValueError("cubic root-field modulus is not monic")
        extension = additive.ft.CubicContext(target.field, decoded_modulus)
        decoded_roots = []
        for primitive_root in primitive_roots:
            decoded_roots.append(
                [
                    extension.e(
                        [
                            model.decode(coefficients[offset : offset + 6])
                            for offset in range(0, 18, 6)
                        ]
                    )
                    for coefficients in primitive_root
                ]
            )
        return {
            "model": model,
            "field": extension,
            "roots": decoded_roots,
            "root_field": {
                "format": "cubic-over-p224-fp6-v1",
                "modulus_low_to_high": bridge.encode(decoded_modulus),
            },
            "quadratic": False,
            "extension_degree": 3,
        }
    if field_kind != "coefficient" or modulus is not None:
        raise ValueError("unsupported root field")
    model = systems.groebner.PrimitiveModel(target.field)
    return {
        "model": model,
        "field": target.field,
        "roots": [
            [model.decode(coefficients) for coefficients in primitive_root]
            for primitive_root in primitive_roots
        ],
        "root_field": {
            "format": "p224-fp6-primitive-v1",
            "prime": hex(model.prime),
            "modulus_low_to_high": [hex(value) for value in model.minpoly],
        },
        "quadratic": False,
        "extension_degree": 1,
    }


def descend_value(value, decoded):
    if decoded["extension_degree"] == 1:
        return value
    if decoded["extension_degree"] == 2:
        return lift.descend_quadratic_value(value)
    if decoded["extension_degree"] == 3:
        if any(value.coeffs[1:]):
            raise ValueError(
                "cubic signed divisor does not descend to the coefficient field"
            )
        return value.coeffs[0]
    raise ValueError("unsupported descent field")


def validate_metadata(
    metadata_path: Path,
    bridge_path: Path,
    additive_path: Path,
    gate_path: Path,
    source_path: Path,
    protocol_path: Path,
):
    metadata = json.loads(metadata_path.read_text())
    if (
        metadata.get("format") != "nist-p224-interpolation-tian-systems-v1"
        or metadata.get("curve") != "P-224"
        or metadata.get("bridge_sha256") != systems.sha256(bridge_path)
        or metadata.get("additive_fixtures_sha256") != systems.sha256(additive_path)
        or metadata.get("interpolation_gate_sha256") != systems.sha256(gate_path)
        or metadata.get("source_fixtures_sha256") != systems.sha256(source_path)
        or metadata.get("protocol_sha256") != systems.sha256(protocol_path)
    ):
        raise ValueError("unqualified interpolation Tian-system metadata")
    rows = metadata.get("systems", [])
    if [row.get("name") for row in rows] != list(FIXTURE_ORDER):
        raise ValueError("interpolation system metadata has the wrong fixture order")
    if metadata.get("training_names") != json.loads(source_path.read_text()).get(
        "training_names"
    ) or metadata.get("heldout_names") != list(fixtures.NEW_HELDOUT):
        raise ValueError("interpolation system metadata changed the frozen split")
    return metadata, {row["name"]: row for row in rows}


def import_roots(
    bridge_path: Path,
    additive_path: Path,
    gate_path: Path,
    source_path: Path,
    protocol_path: Path,
    metadata_path: Path,
    run_dir: Path,
    out_dir: Path,
    names,
    progress=None,
):
    report = progress or (lambda _message: None)
    metadata, metadata_rows = validate_metadata(
        metadata_path,
        bridge_path,
        additive_path,
        gate_path,
        source_path,
        protocol_path,
    )
    requested = tuple(names)
    if not requested or len(set(requested)) != len(requested):
        raise ValueError("request one or more distinct interpolation fixtures")
    unknown = set(requested) - set(FIXTURE_ORDER)
    if unknown:
        raise ValueError(f"unknown interpolation fixtures: {sorted(unknown)}")

    shared, source_json, contexts = systems.build_contexts(
        bridge_path, additive_path, gate_path, source_path, requested
    )
    report(f"rebuilt {len(requested)} interpolation system context(s)")
    if metadata.get("training_names") != source_json["training_names"]:
        raise ValueError("training names do not replay from source fixtures")
    out_dir.mkdir(parents=True, exist_ok=True)
    theta = bridge.normalized_theta_constants(shared["engine"], shared["quotient"])
    even = bridge.EvenKummer(shared["target"], theta)
    outputs = {}

    for name in requested:
        row = metadata_rows[name]
        context = contexts[name]
        if (
            row.get("role") != context["fixture"]["role"]
            or row.get("source_argument_sha256")
            != context["fixture"]["source_argument_sha256"]
            or row.get("system_sha256")
            != lift.canonical_digest(context["equations"])
            or row.get("source_kummer") != bridge.encode(context["source_kummer"])
            or row.get("normalized_good_image")
            != bridge.encode(context["normalized_good_image"])
            or row.get("pivot") != context["pivot"]
        ):
            raise ValueError(f"{name} system metadata does not replay")

        script_path = run_dir / row["julia_script"]
        basis_path = run_dir / row["basis"]
        gb_log_path = run_dir / row["groebner_log"]
        roots_log_path = run_dir / row["roots_log"]
        if systems.sha256(script_path) != row["julia_script_sha256"]:
            raise ValueError(f"{name} Julia exporter changed")
        gb_text = gb_log_path.read_text()
        if (
            "__CONTROL_OK__" not in gb_text
            or "__GB_END__" not in gb_text
            or not basis_path.read_text().strip()
        ):
            raise ValueError(f"{name} Groebner transcript is incomplete")

        field_kind, modulus, primitive_roots = parse_transcript(roots_log_path)
        decoded = decode_roots(
            shared["target"], field_kind, modulus, primitive_roots
        )
        report(f"{name}: decoded {len(decoded['roots'])} {field_kind}-field roots")
        evaluation_field = decoded["field"]
        evaluation_target = (
            lift.lift_target_field(shared["target"], evaluation_field)
            if decoded["extension_degree"] > 1
            else shared["target"]
        )
        evaluation_r2 = evaluation_field.e(shared["r2"])
        evaluation_functions = [
            [evaluation_field.e(coefficient) for coefficient in function]
            for function in shared["functions"]
        ]
        divisor_rows = {}
        root_hashes = []
        for root_index, values in enumerate(decoded["roots"], 1):
            lift.require_exact_root(
                context["equations"], values, evaluation_field
            )
            encoded_root = bridge.encode(values)
            root_hashes.append(additive.json_digest(encoded_root))
            points = [
                (values[2 * index], values[2 * index + 1], evaluation_field.one)
                for index in range(3)
            ]
            evaluation_divisor = bridge.divisor_from_points(
                points, evaluation_target
            )
            divisor = (
                bridge.Divisor(
                    tuple(descend_value(value, decoded) for value in evaluation_divisor.u),
                    tuple(descend_value(value, decoded) for value in evaluation_divisor.v),
                )
                if decoded["extension_degree"] > 1
                else evaluation_divisor
            )
            shared["target"].check(divisor, 3)
            destination_kummer = even.coordinates(even.values(divisor))
            if not bridge.projective_equal(
                destination_kummer, context["source_kummer"]
            ):
                raise ValueError(
                    f"{name} extracted root does not recover the Kummer image"
                )
            good_extension = bridge.good_values(
                points,
                evaluation_r2,
                shared["labels"],
                evaluation_functions,
                evaluation_field,
            )
            good = (
                [descend_value(value, decoded) for value in good_extension]
                if decoded["extension_degree"] > 1
                else good_extension
            )
            if not bridge.projective_equal(good, context["source_image"]):
                raise ValueError(
                    f"{name} extracted root does not recover the good image"
                )
            encoded_divisor = bridge.encode_divisor(divisor)
            digest = additive.json_digest(encoded_divisor)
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
            report(f"{name}: verified root {root_index}/12")

        counts = Counter(
            len(value["ordered_root_indices"]) for value in divisor_rows.values()
        )
        if counts != Counter({6: 2}):
            raise AssertionError(
                f"{name} roots are not two six-permutation divisor orbits"
            )
        artifact = {
            "format": "nist-p224-interpolation-tian-roots-v1",
            "curve": "P-224",
            "fixture": name,
            "role": context["fixture"]["role"],
            "standing": "producer-unverified",
            "bridge_sha256": systems.sha256(bridge_path),
            "additive_fixtures_sha256": systems.sha256(additive_path),
            "interpolation_gate_sha256": systems.sha256(gate_path),
            "source_fixtures_sha256": systems.sha256(source_path),
            "protocol_sha256": systems.sha256(protocol_path),
            "systems_sha256": systems.sha256(metadata_path),
            "source_argument_sha256": context["fixture"][
                "source_argument_sha256"
            ],
            "system_sha256": lift.canonical_digest(context["equations"]),
            "julia_script_sha256": systems.sha256(script_path),
            "basis_sha256": systems.sha256(basis_path),
            "groebner_log_sha256": systems.sha256(gb_log_path),
            "root_extraction_log_sha256": systems.sha256(roots_log_path),
            "root_field": decoded["root_field"],
            "quotient_dimension": 12,
            "root_count": 12,
            "root_sha256": root_hashes,
            "divisor_orbits": sorted(
                divisor_rows.values(), key=lambda value: value["divisor_sha256"]
            ),
            "checks": {
                "all_original_equations_zero": True,
                "all_curve_incidence_checks_pass": True,
                "all_divisors_descend_to_coefficient_field": True,
                "all_good_images_reencoded": True,
                "all_destination_kummer_images_reencoded": True,
                "two_six_permutation_orbits": True,
            },
            "scope": (
                "two exact divisor-sign candidates for one coordinate-input fixture; "
                "destination group orientation, interpolation, exceptional charts, "
                "transpose, composition, DLP reduction, and speed claims remain open"
            ),
        }
        output_path = out_dir / f"p224_interpolation_root_{name.lower()}.json"
        output_path.write_text(json.dumps(artifact, indent=2, sort_keys=True) + "\n")
        outputs[name] = {
            "path": str(output_path),
            "sha256": systems.sha256(output_path),
        }
        report(f"{name}: wrote {output_path}")
    return outputs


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
    parser.add_argument(
        "--metadata",
        type=Path,
        default=ROOT / "artifacts" / "p224_interpolation_tian_systems.json",
    )
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, default=ROOT / "artifacts")
    parser.add_argument("--name", action="append", required=True)
    parser.add_argument("--progress", action="store_true")
    args = parser.parse_args()
    print(
        json.dumps(
            import_roots(
                args.bridge,
                args.additive,
                args.gate,
                args.fixtures,
                args.protocol,
                args.metadata,
                args.run_dir,
                args.out_dir,
                args.name,
                (
                    (lambda message: print(message, file=sys.stderr, flush=True))
                    if args.progress
                    else None
                ),
            ),
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
