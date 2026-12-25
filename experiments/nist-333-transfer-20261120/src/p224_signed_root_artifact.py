#!/usr/bin/env python3
"""Build a compact P-224 signed-root artifact from the exact Julia transcript."""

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


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse_transcript(path):
    lines = path.read_text().splitlines()
    try:
        modulus_line = lines[lines.index("__ROOT_FIELD_MODULUS__") + 1]
        root_count = int(lines[lines.index("__ROOT_COUNT__") + 1])
    except (ValueError, IndexError) as error:
        raise ValueError("incomplete root-extraction transcript") from error
    modulus = [
        [int(coefficient) for coefficient in value.split(",")]
        for value in modulus_line.split(";")
    ]
    roots = []
    for line in lines:
        match = re.fullmatch(r"ROOT\[(\d+)\]=(.*)", line)
        if not match:
            continue
        if int(match.group(1)) != len(roots) + 1:
            raise ValueError("nonconsecutive extracted-root indices")
        values = [
            [int(coefficient) for coefficient in value.split(",")]
            for value in match.group(2).split(";")
        ]
        if len(values) != 7 or any(len(value) != 12 for value in values):
            raise ValueError("invalid extracted-root coefficient dimensions")
        roots.append(values)
    if root_count != len(roots) or root_count != 12:
        raise ValueError("unexpected extracted-root count")
    return modulus, roots


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bridge", type=Path, required=True)
    parser.add_argument("--qualified-system", type=Path, required=True)
    parser.add_argument("--basis", type=Path, required=True)
    parser.add_argument("--transcript", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--orbit-out", type=Path)
    args = parser.parse_args()

    bridge_json = json.loads(args.bridge.read_text())
    qualified = json.loads(args.qualified_system.read_text())
    if (
        bridge_json.get("format") != "nist-p224-destination-weil-bridge-v1"
        or qualified.get("format") != "nist-p224-tian-signed-lift-system-v1"
        or qualified.get("bridge_sha256") != sha256(args.bridge)
    ):
        raise ValueError("root artifact inputs are not the qualified P-224 bridge/system")

    modulus, primitive_roots = parse_transcript(args.transcript)
    setup, target, labels, functions, r2, hashes = lift.bridge.load_p224()
    model = groebner.PrimitiveModel(target.field)
    if modulus[2] != [1, 0, 0, 0, 0, 0]:
        raise ValueError("root-field modulus is not monic")
    q0, q1 = model.decode(modulus[0]), model.decode(modulus[1])
    radicand = q1 * q1 / 4 - q0
    extension = lift.bridge.ft.nist.QuadContext(target.field, radicand)
    extension_target = lift.lift_target_field(target, extension)

    encoded_roots = []
    divisor_digests = []
    descended_divisors = {}
    ordered_root_indices = {}
    for root_index, primitive_root in enumerate(primitive_roots, start=1):
        values = []
        for coefficients in primitive_root:
            constant = model.decode(coefficients[:6])
            linear = model.decode(coefficients[6:])
            # Julia uses b^2+q1*b+q0; Python uses u^2=q1^2/4-q0.
            values.append(extension.e(constant - linear * q1 / 2, linear))
        encoded_roots.append(lift.bridge.encode(values))
        points = [
            (values[2 * index], values[2 * index + 1], extension.one)
            for index in range(3)
        ]
        divisor = lift.bridge.divisor_from_points(points, extension_target)
        descended = lift.bridge.Divisor(
            tuple(lift.descend_quadratic_value(value) for value in divisor.u),
            tuple(lift.descend_quadratic_value(value) for value in divisor.v),
        )
        target.check(descended, 3)
        encoded_divisor = lift.bridge.encode_divisor(descended)
        divisor_digest = lift.json_digest(encoded_divisor)
        divisor_digests.append(divisor_digest)
        descended_divisors.setdefault(divisor_digest, encoded_divisor)
        ordered_root_indices.setdefault(divisor_digest, []).append(root_index)

    orbit_counts = Counter(divisor_digests)
    if sorted(orbit_counts.values()) != [6, 6]:
        raise AssertionError("extracted roots are not two six-permutation divisor orbits")

    selected = encoded_roots[0]
    root_digests = [lift.json_digest(root) for root in encoded_roots]
    result = {
        "format": "nist-p224-tian-signed-root-v2",
        "curve": "P-224",
        "standing": "producer-unverified",
        "bridge_sha256": sha256(args.bridge),
        "system_sha256": qualified["source_fixture"]["system_sha256"],
        "qualified_system_sha256": sha256(args.qualified_system),
        "reference_divisor_sha256": lift.json_digest(
            bridge_json["canonical_origin_divisor"]
        ),
        "orientation": "D-minus-canonical-origin",
        "root_field": {
            "format": "quadratic-over-p224-fp6-v1",
            "coefficient_field_degree": 6,
            "degree": 12,
            "modulus_low_to_high": lift.bridge.encode([q0, q1, target.field.one]),
            "depressed_radicand": lift.bridge.encode(radicand),
            "element_encoding": {
                "a": "P-224 cubic-over-quadratic coefficient-field element",
                "b": "u times a coefficient-field element",
                "relation": "u^2=depressed_radicand",
            },
        },
        "basis_sha256": sha256(args.basis),
        "extraction_transcript_sha256": sha256(args.transcript),
        "quotient_dimension": 12,
        "root_count": 12,
        "selected_root_index": 1,
        "root_sha256": root_digests,
        "all_roots_sha256": lift.json_digest(encoded_roots),
        "divisor_orbits": [
            {"divisor_sha256": digest, "ordered_root_count": count}
            for digest, count in sorted(orbit_counts.items())
        ],
        "basis_residuals_zero": True,
        "values": selected,
        "scope": (
            "one exact quadratic-field root plus hashes for all twelve extracted ordered roots; "
            "original eleven-equation and Kummer re-encoding verification remains separate"
        ),
    }
    encoded_result = json.dumps(result, indent=2, sort_keys=True) + "\n"
    args.out.write_text(encoded_result)
    if args.orbit_out:
        orbit_result = {
            "format": "nist-p224-tian-signed-divisor-orbits-v1",
            "curve": "P-224",
            "standing": "producer-unverified",
            "bridge_sha256": sha256(args.bridge),
            "system_sha256": qualified["source_fixture"]["system_sha256"],
            "signed_root_sha256": hashlib.sha256(encoded_result.encode()).hexdigest(),
            "basis_sha256": sha256(args.basis),
            "extraction_transcript_sha256": sha256(args.transcript),
            "root_count": 12,
            "selected_root_index": 1,
            "selected_divisor_sha256": divisor_digests[0],
            "root_sha256": root_digests,
            "all_roots_sha256": lift.json_digest(encoded_roots),
            "divisor_orbits": [
                {
                    "divisor_sha256": digest,
                    "ordered_root_count": count,
                    "ordered_root_indices": ordered_root_indices[digest],
                    "representative_root_index": ordered_root_indices[digest][0],
                    "representative_divisor": descended_divisors[digest],
                }
                for digest, count in sorted(orbit_counts.items())
            ],
            "scope": (
                "one descended divisor representative and the ordered-root indices for each "
                "six-permutation orbit; destination-group inverse verification remains separate"
            ),
        }
        args.orbit_out.write_text(
            json.dumps(orbit_result, indent=2, sort_keys=True) + "\n"
        )
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
