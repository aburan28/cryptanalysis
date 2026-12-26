#!/usr/bin/env python3
"""Verify a labelled bitangent marking and quartic coordinate descent.

This is the fail-closed boundary between an external P-224 marking recovery
and the destination Weil bridge.  It does not discover bitangents or an
isomorphism.  It verifies that supplied data contain the full labelled
28-bitangent set, that the labels follow from the ordered Aronhold anchors,
and that one invertible coordinate change carries both the quartic and every
line to the retained base-field model.

The retained P-256 data are an executable positive control.  P-224 requires
an explicit receipt and remains blocked while that receipt is unavailable.
All output is producer-unverified.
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
    "finite_field_theta", ROOT / "src" / "finite_field_theta.py"
)
ft = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["finite_field_theta"] = ft
SPEC.loader.exec_module(ft)


FORMAT = "nist-marking-descent-receipt-v1"
VERIFICATION_FORMAT = "nist-marking-descent-verification-v1"
ORIENTATION = "source_coordinates=A*base_coordinates; source_line maps to source_line*A"
CANONICAL_ARONHOLD_CHARACTERISTICS = (
    (1, 1, 1, 1, 1, 1),
    (0, 0, 1, 0, 1, 1),
    (0, 1, 1, 0, 0, 1),
    (1, 0, 1, 1, 0, 0),
    (1, 0, 0, 1, 0, 1),
    (1, 1, 0, 0, 1, 0),
    (0, 1, 0, 1, 1, 0),
)


def normalize_line(line, field):
    for coefficient in reversed(line):
        if coefficient:
            inverse = coefficient.inverse()
            return tuple(value * inverse for value in line)
    raise ValueError("zero line")


def determinant3(matrix):
    return (
        matrix[0][0] * (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1])
        - matrix[0][1] * (matrix[1][0] * matrix[2][2] - matrix[1][2] * matrix[2][0])
        + matrix[0][2] * (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0])
    )


def matrix_inverse(matrix, field):
    columns = [
        ft.solve_linear(
            [list(row) for row in matrix],
            [field.e(int(index == column)) for index in range(3)],
        )
        for column in range(3)
    ]
    return [[columns[column][row] for column in range(3)] for row in range(3)]


def line_multiply(line, matrix, field):
    return normalize_line(
        tuple(
            sum((line[index] * matrix[index][column] for index in range(3)), field.zero)
            for column in range(3)
        ),
        field,
    )


def substitute_quartic(quartic, matrix, field):
    forms = [
        {
            (1, 0, 0): matrix[index][0],
            (0, 1, 0): matrix[index][1],
            (0, 0, 1): matrix[index][2],
        }
        for index in range(3)
    ]
    output = {}
    for monomial, coefficient in quartic.items():
        term = {(0, 0, 0): coefficient}
        for index, exponent in enumerate(monomial):
            for _ in range(exponent):
                term = ft.poly_mul(term, forms[index])
        output = ft.poly_add(output, term)
    return {monomial: coefficient for monomial, coefficient in output.items() if coefficient}


def proportional(left, right, field):
    support = set(left) | set(right)
    pivot = next(
        (
            monomial
            for monomial in sorted(support, reverse=True)
            if right.get(monomial, field.zero)
        ),
        None,
    )
    if pivot is None or not left.get(pivot, field.zero):
        return None
    scalar = left[pivot] / right[pivot]
    if all(
        left.get(monomial, field.zero) == scalar * right.get(monomial, field.zero)
        for monomial in support
    ):
        return scalar
    return None


def matrix_rank(rows):
    matrix = [list(row) for row in rows]
    rank = 0
    for column in range(len(matrix[0])):
        pivot = next((row for row in range(rank, len(matrix)) if matrix[row][column]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        inverse = matrix[rank][column].inverse()
        matrix[rank] = [value * inverse for value in matrix[rank]]
        for row in range(len(matrix)):
            if row != rank and matrix[row][column]:
                scale = matrix[row][column]
                matrix[row] = [
                    left - scale * right
                    for left, right in zip(matrix[row], matrix[rank])
                ]
        rank += 1
    return rank


def bitangent_contact(quartic, line, field):
    a, b, c = line
    zero, one = field.zero, field.one
    if c:
        first, second = [one, zero, -a / c], [zero, one, -b / c]
    elif b:
        first, second = [one, -a / b, zero], [zero, zero, one]
    else:
        first, second = [zero, one, zero], [zero, zero, one]
    charts = (
        (first, second),
        ([x + y for x, y in zip(first, second)], second),
        (first, [x + y for x, y in zip(first, second)]),
    )
    for first, second in charts:
        restriction = ft.restricted_univariate(quartic, first, second, field)
        if len(restriction) != 5:
            continue
        derivative = [(index + 1) * restriction[index + 1] for index in range(4)]
        common = ft.univariate_gcd(restriction, derivative)
        if len(common) != 3:
            continue
        square = ft.univariate_mul(common, common)
        scalar = restriction[-1] / square[-1]
        if restriction == [scalar * value for value in square]:
            return first, second, common
    raise ValueError("line is not a bitangent with a quadratic contact divisor")


def contact_rows(contact, field):
    first, second, common = contact
    coordinates = [[second[index], first[index]] for index in range(3)]
    pairs = ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))
    columns = []
    for left, right in pairs:
        value = ft.univariate_mul(coordinates[left], coordinates[right]) + [field.zero] * 3
        columns.append(value[:3])
    return [
        [columns[column][degree] for column in range(6)]
        + [field.zero] * 3
        for degree in range(3)
    ], common


def syzygetic(contacts, indices, field):
    rows = []
    for position, index in enumerate(indices):
        contact, common = contacts[index]
        block, _ = contact_rows(contact, field)
        for degree, row in enumerate(block):
            row[6 + position] = -common[degree]
            rows.append(row)
    return matrix_rank(rows) < 9


def xor(*values):
    return tuple(sum(bits) & 1 for bits in zip(*values))


def parity(characteristic):
    return sum(characteristic[index] * characteristic[index + 3] for index in range(3)) & 1


def enumerate_aronhold_completions(contacts, line_count, fixed_indices, field):
    """Enumerate unordered three-line completions of four Aronhold anchors."""
    if len(fixed_indices) != 4 or len(set(fixed_indices)) != 4:
        raise ValueError("exactly four distinct fixed Aronhold anchors are required")
    if any(
        syzygetic(contacts, triple, field)
        for triple in itertools.combinations(fixed_indices, 3)
    ):
        raise ValueError("the four fixed lines do not extend an Aronhold system")
    candidates = [
        index
        for index in range(line_count)
        if index not in fixed_indices
        and not any(
            syzygetic(contacts, (*pair, index), field)
            for pair in itertools.combinations(fixed_indices, 2)
        )
    ]
    completions = []
    for completion in itertools.combinations(candidates, 3):
        seven = tuple(fixed_indices) + completion
        if not any(
            syzygetic(contacts, triple, field)
            for triple in itertools.combinations(seven, 3)
        ):
            completions.append(tuple(sorted(completion)))
    return candidates, sorted(completions)


def verify_characteristic_labels(
    quartic, labelled_lines, aronhold_lines, aronhold_characteristics, field
):
    if len(aronhold_lines) != 7 or len(aronhold_characteristics) != 7:
        raise ValueError("exactly seven ordered Aronhold anchors are required")
    normalized_anchors = [normalize_line(line, field) for line in aronhold_lines]
    if len(set(normalized_anchors)) != 7:
        raise ValueError("Aronhold anchors are not distinct")
    labels_by_line = {
        normalize_line(line, field): tuple(label) for label, line in labelled_lines
    }
    if len(labels_by_line) != 28 or len(set(labels_by_line.values())) != 28:
        raise ValueError("receipt must contain 28 distinct labelled projective lines")
    anchors = [tuple(value) for value in aronhold_characteristics]
    if any(len(value) != 6 or parity(value) != 1 for value in anchors):
        raise ValueError("Aronhold anchor characteristics must be odd six-bit values")
    for line, expected in zip(normalized_anchors, anchors):
        if labels_by_line.get(line) != expected:
            raise ValueError("ordered Aronhold anchor label mismatch")
    all_lines = list(labels_by_line)
    contacts = {}
    for index, line in enumerate(all_lines):
        contact = bitangent_contact(quartic, line, field)
        contacts[index] = (contact, contact[2])
    line_index = {line: index for index, line in enumerate(all_lines)}
    anchor_indices = [line_index[line] for line in normalized_anchors]
    if any(
        syzygetic(contacts, triple, field)
        for triple in itertools.combinations(anchor_indices, 3)
    ):
        raise ValueError("ordered anchors are not an Aronhold system")
    completion_candidates, completions = enumerate_aronhold_completions(
        contacts, len(all_lines), anchor_indices[:4], field
    )
    supplied_completion = tuple(sorted(anchor_indices[4:]))
    if supplied_completion not in completions:
        raise ValueError("supplied final three anchors are not an enumerated completion")
    pairs = list(itertools.combinations(range(7), 2))
    theory = {}
    for characteristic in {xor(anchors[left], anchors[right]) for left, right in pairs}:
        fingerprint = tuple(
            parity(xor(characteristic, anchors[left], anchors[right])) == 1
            for left, right in pairs
        )
        theory[fingerprint] = characteristic
    for line in set(all_lines) - set(normalized_anchors):
        fingerprint = tuple(
            syzygetic(
                contacts,
                (line_index[line], anchor_indices[left], anchor_indices[right]),
                field,
            )
            for left, right in pairs
        )
        if fingerprint not in theory or labels_by_line[line] != theory[fingerprint]:
            raise ValueError("syzygetic fingerprint does not match supplied characteristic")
    completion_characteristics = sorted(
        [
            sorted(labels_by_line[all_lines[index]] for index in completion)
            for completion in completions
        ]
    )
    return labels_by_line, {
        "fixed_anchor_count": 4,
        "candidate_fifth_anchor_count": len(completion_candidates),
        "completion_count": len(completions),
        "completion_characteristics": [
            [list(characteristic) for characteristic in completion]
            for completion in completion_characteristics
        ],
        "supplied_completion_is_enumerated": True,
    }


def verify_marking_descent(
    source_quartic,
    base_quartic,
    coordinate_change,
    labelled_lines,
    aronhold_lines,
    aronhold_characteristics,
    field,
    prime,
):
    if len(coordinate_change) != 3 or any(len(row) != 3 for row in coordinate_change):
        raise ValueError("coordinate change must be 3 by 3")
    if not determinant3(coordinate_change):
        raise ValueError("coordinate change is singular")
    scalar = proportional(
        substitute_quartic(source_quartic, coordinate_change, field),
        base_quartic,
        field,
    )
    if scalar is None:
        raise ValueError("coordinate change does not carry the source quartic to the retained base quartic")
    labels_by_source, completion_audit = verify_characteristic_labels(
        source_quartic,
        labelled_lines,
        aronhold_lines,
        aronhold_characteristics,
        field,
    )
    inverse = matrix_inverse(coordinate_change, field)
    descended = {}
    for source_line, label in labels_by_source.items():
        base_line = line_multiply(source_line, coordinate_change, field)
        if not ft.line_is_bitangent(base_quartic, base_line, field):
            raise ValueError("descended line is not a bitangent of the retained base quartic")
        if line_multiply(base_line, inverse, field) != source_line:
            raise ValueError("line coordinate round trip failed")
        if label in descended:
            raise ValueError("duplicate descended characteristic")
        descended[label] = base_line
    labels_by_descended = {line: label for label, line in descended.items()}
    frobenius_permutation = {}
    for label, line in descended.items():
        conjugate = normalize_line(
            tuple(coefficient**prime for coefficient in line), field
        )
        if conjugate not in labels_by_descended:
            raise ValueError("descended bitangents are not closed under base-field Frobenius")
        frobenius_permutation[label] = labels_by_descended[conjugate]
    seen, orbit_lengths = set(), []
    for label in sorted(descended):
        if label in seen:
            continue
        orbit, current = [], label
        while current not in orbit:
            orbit.append(current)
            current = frobenius_permutation[current]
        if current != label:
            raise ValueError("Frobenius line action is not a permutation")
        seen.update(orbit)
        orbit_lengths.append(len(orbit))
    changed = [list(row) for row in coordinate_change]
    changed[0][0] += field.one
    mutation_rejected = (
        proportional(
            substitute_quartic(source_quartic, changed, field),
            base_quartic,
            field,
        )
        is None
    )
    if not mutation_rejected:
        raise ValueError("changed coordinate matrix was not rejected")
    return {
        "quartic_pullback_scalar": scalar,
        "descended_lines": descended,
        "line_count": len(descended),
        "source_bitangent_checks": 28,
        "descended_bitangent_checks": 28,
        "labels_recomputed_from_syzygetic_fingerprints": True,
        "aronhold_completion_audit": completion_audit,
        "descended_lines_closed_under_frobenius": True,
        "frobenius_orbit_lengths": sorted(orbit_lengths),
        "coordinate_round_trip_checks": 28,
        "mutation_controls": {"changed_coordinate_matrix_rejected": True},
    }


def decode_fp3(value, field):
    return field.e(
        [
            int(coefficient, 16) if isinstance(coefficient, str) else int(coefficient)
            for coefficient in value
        ]
    )


def decode_p256_theta_value(value, field):
    if isinstance(value, dict):
        if any(int(coefficient, 16) for coefficient in value["b"]):
            raise ValueError("P-256 control value is not in the cubic subfield")
        value = value["a"]
    return decode_fp3(value, field)


def decode_p224_value(value, field):
    if not isinstance(value, list) or len(value) != 3:
        raise ValueError("P-224 F_(p^6) value must have three cubic coefficients")
    coefficients = []
    for coefficient in value:
        if set(coefficient) != {"a", "b"}:
            raise ValueError("invalid P-224 quadratic coefficient")
        a = [
            int(entry, 16) if isinstance(entry, str) else int(entry)
            for entry in coefficient["a"]
        ]
        b = [
            int(entry, 16) if isinstance(entry, str) else int(entry)
            for entry in coefficient["b"]
        ]
        coefficients.append(field.base.e(a, b))
    return field.e(coefficients)


def encode(value):
    if isinstance(value, (tuple, list)):
        return [encode(item) for item in value]
    return value.as_json()


def file_hash(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_p224_receipt(receipt_path):
    theta_path = ROOT / "artifacts" / "p224_finite_field_theta.json"
    descended_path = ROOT / "artifacts" / "p224_descended_quartic.json"
    expected_hashes = {
        theta_path.name: file_hash(theta_path),
        descended_path.name: file_hash(descended_path),
    }
    payload = json.loads(receipt_path.read_text())
    if payload.get("format") != FORMAT or payload.get("curve") != "P-224":
        raise ValueError("unsupported P-224 marking receipt")
    if payload.get("orientation") != ORIENTATION:
        raise ValueError("P-224 receipt has the wrong coordinate orientation")
    if payload.get("input_sha256") != expected_hashes:
        raise ValueError("P-224 receipt is not bound to the retained quartics")
    theta = json.loads(theta_path.read_text())
    descended_artifact = json.loads(descended_path.read_text())
    setup = ft.p224_setup()
    field = setup["field"]
    source_quartic = {
        tuple(row["exponents_xyz"]): decode_p224_value(row["coefficient"], field)
        for row in theta["quartic"]
    }
    base_quartic = {
        tuple(row["exponents_xyz"]): field.e(int(row["coefficient"]))
        for row in descended_artifact["terms"]
    }
    coordinate_change = [
        [decode_p224_value(value, field) for value in row]
        for row in payload["coordinate_change"]
    ]
    source_anchors = [
        tuple(decode_p224_value(value, field) for value in line)
        for line in payload["aronhold_lines"]
    ]
    labelled_lines = [
        (
            tuple(row["characteristic"]),
            tuple(decode_p224_value(value, field) for value in row["coefficients"]),
        )
        for row in payload["lines"]
    ]
    verification = verify_marking_descent(
        source_quartic,
        base_quartic,
        coordinate_change,
        labelled_lines,
        source_anchors,
        CANONICAL_ARONHOLD_CHARACTERISTICS,
        field,
        setup["curve"]["p"],
    )
    canonical_line = normalize_line((field.one, field.zero, field.zero), field)
    canonical = next(
        (label for label, line in verification["descended_lines"].items() if line == canonical_line),
        None,
    )
    if canonical is None:
        raise ValueError("the retained rational bitangent X=0 is absent from the descended marking")
    return {
        "format": VERIFICATION_FORMAT,
        "curve": "P-224",
        "standing": "producer-unverified",
        "mode": "external-recovery-receipt",
        "orientation": ORIENTATION,
        "input_sha256": expected_hashes,
        "receipt_sha256": file_hash(receipt_path),
        "coordinate_change": encode(coordinate_change),
        "canonical_rational_bitangent": {
            "line": "X=0",
            "characteristic": list(canonical),
        },
        "quartic_pullback_scalar": encode(verification["quartic_pullback_scalar"]),
        "descended_lines": [
            {"characteristic": list(label), "coefficients": encode(line)}
            for label, line in sorted(verification["descended_lines"].items())
        ],
        **{
            key: value
            for key, value in verification.items()
            if key not in {"descended_lines", "quartic_pullback_scalar"}
        },
        "scope": "marking/descent verification only; no signed map, dual, DLP, or speedup",
    }


def build_p256_control():
    theta_path = ROOT / "artifacts" / "p256_finite_field_theta.json"
    full_path = ROOT / "artifacts" / "p256_full_bitangents.json"
    aronhold_path = ROOT / "artifacts" / "p256_aronhold_frobenius.json"
    theta = json.loads(theta_path.read_text())
    full = json.loads(full_path.read_text())
    aronhold = json.loads(aronhold_path.read_text())
    retained_anchors = tuple(
        tuple(value) for value in aronhold["aronhold_characteristics"]
    )
    if retained_anchors != CANONICAL_ARONHOLD_CHARACTERISTICS:
        raise ValueError("retained P-256 control uses an unexpected Aronhold convention")
    setup = ft.p256_setup()
    field = setup["field"].base
    source_quartic = {
        tuple(row["exponents_xyz"]): decode_p256_theta_value(row["coefficient"], field)
        for row in theta["quartic"]
    }
    source_anchors = [
        tuple(decode_p256_theta_value(value, field) for value in line)
        for line in theta["aronhold_lines"]
    ]
    descent = full["frobenius_descent"]["hilbert_90_descent"]
    coordinate_change = [
        [decode_p256_theta_value(value, field) for value in row]
        for row in descent["hilbert_90_matrix"]
    ]
    base_quartic = {
        tuple(row["exponents_xyz"]): field.e(int(row["coefficient"], 16))
        for row in descent["base_field_quartic"]
    }
    labelled_lines = [
        (
            tuple(row["characteristic"]),
            tuple(decode_fp3(value, field) for value in row["coefficients"]),
        )
        for row in full["lines"]
    ]
    verification = verify_marking_descent(
        source_quartic,
        base_quartic,
        coordinate_change,
        labelled_lines,
        source_anchors,
        CANONICAL_ARONHOLD_CHARACTERISTICS,
        field,
        setup["curve"]["p"],
    )
    return {
        "format": VERIFICATION_FORMAT,
        "curve": "P-256",
        "standing": "producer-unverified",
        "mode": "retained-positive-control",
        "orientation": ORIENTATION,
        "input_sha256": {
            path.name: hashlib.sha256(path.read_bytes()).hexdigest()
            for path in (theta_path, full_path, aronhold_path)
        },
        **{
            key: value
            for key, value in verification.items()
            if key not in {"descended_lines", "quartic_pullback_scalar"}
        },
        "scope": "marking/descent verification only; no signed map, dual, DLP, or speedup",
    }


def main():
    parser = argparse.ArgumentParser()
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument("--control-p256", action="store_true")
    selection.add_argument("--receipt", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.receipt:
        result = build_p224_receipt(args.receipt)
    else:
        result = build_p256_control()
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.out:
        args.out.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
