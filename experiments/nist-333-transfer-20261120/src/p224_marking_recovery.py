#!/usr/bin/env python3
"""Recover the P-224 theta marking from retained exact artifacts.

The seven ordered source Aronhold lines determine a projective frame.  This
module matches its first four lines against every compatible ordered frame in
the recovered 28-line set, rejects candidates on exact quartic evaluations,
and requires the surviving coordinate change to carry the complete source
quartic to the retained descended quartic.  It then transports all 28 lines
back to the source model and assigns their odd theta characteristics from the
seven-anchor syzygetic fingerprints.

The output is a receipt for ``marking_descent_receipt.py``.  It is not a
signed divisor, a Jacobian map, or an independent verification result.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import itertools
import json
import sys
import time
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "marking_descent_receipt", ROOT / "src" / "marking_descent_receipt.py"
)
receipt = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["marking_descent_receipt"] = receipt
SPEC.loader.exec_module(receipt)


FORMAT = "nist-p224-marking-recovery-v1"


def file_hash(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def decode_fp3_in_p224(value, field):
    if not isinstance(value, list) or len(value) != 3:
        raise ValueError("P-224 F_(p^3) value must have three coefficients")
    coefficients = [int(entry, 16) if isinstance(entry, str) else int(entry) for entry in value]
    return field.e([field.base.e(coefficient) for coefficient in coefficients])


def decode_p224_theta_fp3(value, field):
    if not isinstance(value, list) or len(value) != 3:
        raise ValueError("P-224 theta value must have three cubic coefficients")
    coefficients = []
    for coefficient in value:
        if set(coefficient) != {"a", "b"} or any(
            int(entry, 16) if isinstance(entry, str) else int(entry)
            for entry in coefficient["b"]
        ):
            raise ValueError("P-224 theta quartic is not in the cubic subfield")
        if len(coefficient["a"]) != 1:
            raise ValueError("unexpected P-224 prime-field coefficient encoding")
        entry = coefficient["a"][0]
        coefficients.append(int(entry, 16) if isinstance(entry, str) else int(entry))
    return field.e(coefficients)


def encode(value):
    if isinstance(value, (list, tuple)):
        return [encode(item) for item in value]
    return value.as_json()


def polynomial_value(polynomial, point, field):
    answer = field.zero
    for monomial, coefficient in polynomial.items():
        term = coefficient
        for coordinate, exponent in zip(point, monomial):
            term *= coordinate**exponent
        answer += term
    return answer


def matrix_vector(matrix, vector, field):
    return [
        sum((matrix[row][column] * vector[column] for column in range(3)), field.zero)
        for row in range(3)
    ]


def matrix_from_frame(first, second, third, fourth, field):
    """Map X,Y,Z,X+Y+Z to four projective target lines."""
    rows = [first, second, third]
    if not receipt.determinant3(rows):
        return None
    coefficients = receipt.ft.solve_linear(
        [[rows[row][column] for row in range(3)] for column in range(3)],
        list(fourth),
    )
    if not all(coefficients):
        return None
    matrix = [
        [coefficients[row] * value for value in rows[row]]
        for row in range(3)
    ]
    return matrix if receipt.determinant3(matrix) else None


def probe_points(base_quartic, field, count=5):
    points = []
    for coordinates in itertools.product(range(4), repeat=3):
        if coordinates == (0, 0, 0):
            continue
        point = [field.e(value) for value in coordinates]
        value = polynomial_value(base_quartic, point, field)
        if value:
            points.append((point, value))
        if len(points) == count:
            return points
    raise RuntimeError("could not find enough deterministic quartic probe points")


def passes_probes(source_quartic, matrix, probes, field):
    first_point, first_base = probes[0]
    first_source = polynomial_value(
        source_quartic, matrix_vector(matrix, first_point, field), field
    )
    if not first_source:
        return False
    return all(
        polynomial_value(source_quartic, matrix_vector(matrix, point, field), field)
        * first_base
        == first_source * base_value
        for point, base_value in probes[1:]
    )


def compatible_frames(base_quartic, lines, field):
    contacts = {}
    for index, line in enumerate(lines):
        contact = receipt.bitangent_contact(base_quartic, line, field)
        contacts[index] = (contact, contact[2])
    syzygetic_triples = {
        triple
        for triple in itertools.combinations(range(len(lines)), 3)
        if receipt.syzygetic(contacts, triple, field)
    }
    frames = [
        frame
        for frame in itertools.combinations(range(len(lines)), 4)
        if not any(tuple(sorted(triple)) in syzygetic_triples for triple in itertools.combinations(frame, 3))
    ]
    return contacts, syzygetic_triples, frames


def recover_coordinate_change(source_quartic, base_quartic, target_lines, field):
    stage_started = time.monotonic()
    contacts, syzygetic_triples, frames = compatible_frames(
        base_quartic, target_lines, field
    )
    print(
        "P224_MARKING_STAGE frames"
        f" contacts={len(contacts)} syzygetic_triples={len(syzygetic_triples)}"
        f" compatible_unordered={len(frames)}"
        f" elapsed_s={time.monotonic() - stage_started:.3f}",
        file=sys.stderr,
        flush=True,
    )
    probes = probe_points(base_quartic, field)
    tested = 0
    probe_survivors = 0
    exact_matches = []
    assignments = []
    for frame in frames:
        for ordered in itertools.permutations(frame):
            tested += 1
            matrix = matrix_from_frame(*(target_lines[index] for index in ordered), field)
            if matrix is None or not passes_probes(source_quartic, matrix, probes, field):
                if tested % 10000 == 0:
                    print(
                        "P224_MARKING_STAGE search"
                        f" tested={tested} probe_survivors={probe_survivors}"
                        f" exact_matches={len(exact_matches)}"
                        f" elapsed_s={time.monotonic() - stage_started:.3f}",
                        file=sys.stderr,
                        flush=True,
                    )
                continue
            probe_survivors += 1
            scalar = receipt.proportional(
                receipt.substitute_quartic(source_quartic, matrix, field),
                base_quartic,
                field,
            )
            if scalar is not None:
                normalized = tuple(tuple(row) for row in matrix)
                if normalized not in exact_matches:
                    exact_matches.append(normalized)
                    assignments.append(tuple(ordered))
    if len(exact_matches) != 1:
        raise RuntimeError(
            f"expected one exact P-224 coordinate change, found {len(exact_matches)}"
        )
    return [list(row) for row in exact_matches[0]], {
        "contact_count": len(contacts),
        "syzygetic_triple_count": len(syzygetic_triples),
        "compatible_unordered_frame_count": len(frames),
        "ordered_frame_count_tested": tested,
        "probe_survivor_count": probe_survivors,
        "exact_coordinate_change_count": len(exact_matches),
        "matched_first_four_line_indices": list(assignments[0]),
    }


def assign_characteristics(source_quartic, source_lines, source_anchors, field):
    normalized_lines = [receipt.normalize_line(line, field) for line in source_lines]
    if len(set(normalized_lines)) != 28:
        raise ValueError("transport did not produce 28 distinct source lines")
    normalized_anchors = [receipt.normalize_line(line, field) for line in source_anchors]
    line_index = {line: index for index, line in enumerate(normalized_lines)}
    if any(anchor not in line_index for anchor in normalized_anchors):
        raise ValueError("transported line set does not contain every source Aronhold anchor")
    contacts = {}
    for index, line in enumerate(normalized_lines):
        contact = receipt.bitangent_contact(source_quartic, line, field)
        contacts[index] = (contact, contact[2])
    anchor_indices = [line_index[line] for line in normalized_anchors]
    if any(
        receipt.syzygetic(contacts, triple, field)
        for triple in itertools.combinations(anchor_indices, 3)
    ):
        raise ValueError("retained seven source lines are not an Aronhold system")
    anchors = receipt.CANONICAL_ARONHOLD_CHARACTERISTICS
    labels = {line: characteristic for line, characteristic in zip(normalized_anchors, anchors)}
    pairs = list(itertools.combinations(range(7), 2))
    theory = {}
    for characteristic in {receipt.xor(anchors[left], anchors[right]) for left, right in pairs}:
        fingerprint = tuple(
            receipt.parity(receipt.xor(characteristic, anchors[left], anchors[right])) == 1
            for left, right in pairs
        )
        theory[fingerprint] = characteristic
    for line in normalized_lines:
        if line in labels:
            continue
        fingerprint = tuple(
            receipt.syzygetic(
                contacts,
                (line_index[line], anchor_indices[left], anchor_indices[right]),
                field,
            )
            for left, right in pairs
        )
        if fingerprint not in theory:
            raise ValueError("a transported line has no theta-characteristic fingerprint")
        labels[line] = theory[fingerprint]
    if len(labels) != 28 or len(set(labels.values())) != 28:
        raise ValueError("theta-characteristic assignment is not bijective")
    return labels


def build_recovery(theta_path, lines_path, descended_path):
    theta = json.loads(theta_path.read_text())
    recovered = json.loads(lines_path.read_text())
    descended = json.loads(descended_path.read_text())
    if theta.get("curve") != "P-224" or len(theta.get("aronhold_lines", [])) != 7:
        raise ValueError("P-224 theta artifact does not retain seven Aronhold lines")
    if recovered.get("distinct_projective_line_count") != 28:
        raise ValueError("P-224 recovery artifact does not contain 28 lines")
    setup = receipt.ft.p224_setup()
    field = setup["field"]
    curve = setup["curve"]
    frame_field = receipt.ft.nist.FFContext(
        curve["p"], [curve["b"], curve["a"], 0, 1]
    )
    source_quartic = {
        tuple(row["exponents_xyz"]): receipt.decode_p224_value(row["coefficient"], field)
        for row in theta["quartic"]
    }
    frame_base_quartic = {
        tuple(row["exponents_xyz"]): frame_field.e(int(row["coefficient"]))
        for row in descended["terms"]
    }
    frame_source_quartic = {
        tuple(row["exponents_xyz"]): decode_p224_theta_fp3(
            row["coefficient"], frame_field
        )
        for row in theta["quartic"]
    }
    base_quartic = {
        tuple(row["exponents_xyz"]): field.e(int(row["coefficient"]))
        for row in descended["terms"]
    }
    source_anchors = [
        tuple(receipt.decode_p224_value(value, field) for value in line)
        for line in theta["aronhold_lines"]
    ]
    frame_target_lines = [
        receipt.normalize_line(
            tuple(
                frame_field.e(
                    [int(entry, 16) if isinstance(entry, str) else int(entry) for entry in value]
                )
                for value in row["coefficients"]
            ),
            frame_field,
        )
        for row in recovered["lines"]
    ]
    target_lines = [
        receipt.normalize_line(
            tuple(decode_fp3_in_p224(value, field) for value in row["coefficients"]),
            field,
        )
        for row in recovered["lines"]
    ]
    if len(set(target_lines)) != 28:
        raise ValueError("P-224 recovered line set is not projectively distinct")
    frame_coordinate_change, search = recover_coordinate_change(
        frame_source_quartic, frame_base_quartic, frame_target_lines, frame_field
    )
    coordinate_change = [
        [decode_fp3_in_p224(value.as_json(), field) for value in row]
        for row in frame_coordinate_change
    ]
    inverse = receipt.matrix_inverse(coordinate_change, field)
    source_lines = [receipt.line_multiply(line, inverse, field) for line in target_lines]
    labels = assign_characteristics(source_quartic, source_lines, source_anchors, field)
    labelled_lines = sorted((characteristic, line) for line, characteristic in labels.items())
    input_hashes = {
        theta_path.name: file_hash(theta_path),
        descended_path.name: file_hash(descended_path),
    }
    payload = {
        "format": receipt.FORMAT,
        "curve": "P-224",
        "standing": "producer-unverified",
        "orientation": receipt.ORIENTATION,
        "input_sha256": input_hashes,
        "line_recovery_sha256": file_hash(lines_path),
        "coordinate_change": encode(coordinate_change),
        "aronhold_lines": encode(source_anchors),
        "lines": [
            {"characteristic": list(characteristic), "coefficients": encode(line)}
            for characteristic, line in labelled_lines
        ],
        "search": search,
        "scope": "P-224 marking recovery only; no signed divisor, Jacobian map, dual, DLP, or speedup",
    }
    # Exercise the same fail-closed verifier that consumes the persisted receipt.
    verification = receipt.verify_marking_descent(
        source_quartic,
        base_quartic,
        coordinate_change,
        labelled_lines,
        source_anchors,
        receipt.CANONICAL_ARONHOLD_CHARACTERISTICS,
        field,
        setup["curve"]["p"],
    )
    payload["verification_summary"] = {
        "line_count": verification["line_count"],
        "frobenius_orbit_lengths": verification["frobenius_orbit_lengths"],
        "coordinate_round_trip_checks": verification["coordinate_round_trip_checks"],
        "completion_count": verification["aronhold_completion_audit"]["completion_count"],
        "changed_coordinate_matrix_rejected": verification["mutation_controls"][
            "changed_coordinate_matrix_rejected"
        ],
    }
    return payload


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--theta",
        type=Path,
        default=ROOT / "artifacts" / "p224_finite_field_theta.json",
    )
    parser.add_argument(
        "--lines",
        type=Path,
        default=ROOT / "artifacts" / "p224_unlabelled_bitangents.json",
    )
    parser.add_argument(
        "--descended",
        type=Path,
        default=ROOT / "artifacts" / "p224_descended_quartic.json",
    )
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    result = build_recovery(args.theta, args.lines, args.descended)
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.out:
        args.out.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
