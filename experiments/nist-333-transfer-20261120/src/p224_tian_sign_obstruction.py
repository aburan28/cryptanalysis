#!/usr/bin/env python3
"""Certify the finite sign obstruction of the localized P-224 Tian graph.

The retained level-2 graph has two effective-divisor lifts for each of 23
source fixtures.  This module replays both lifts in permutation-invariant
coordinates, checks that the localized destination equations cut reduced
points there, and records a deterministic scalar that distinguishes the
already oriented finite pairs.

The output is deliberately narrower than a global degree-two or signed-map
claim.  It relies on the retained producer-side Groebner root census and does
not construct an odd rational section, an exceptional atlas, or a transpose.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import re
import sys
import time
from dataclasses import dataclass
from pathlib import Path


ROOT = Path(__file__).parents[1]


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


symmetric = load_module(
    "p224_symmetric_divisor_groebner",
    ROOT / "src" / "p224_symmetric_divisor_groebner.py",
)
additive = load_module(
    "p224_additive_ladder", ROOT / "src" / "p224_additive_ladder.py"
)
ladder = load_module(
    "p224_symmetric_ladder", ROOT / "src" / "p224_symmetric_ladder.py"
)
lift = symmetric.lift
bridge = lift.bridge


COORDINATES = ("s1", "s2", "s3", "v0", "v1", "v2")


@dataclass(frozen=True)
class Family:
    name: str
    source_file: str
    source_format: str
    systems_file: str
    systems_format: str
    orientation_file: str
    orientation_format: str
    root_prefix: str
    root_format: str
    alternate_key: str


FAMILIES = (
    Family(
        "additive",
        "p224_additive_source_fixtures.json",
        "nist-p224-additive-source-fixtures-v1",
        "p224_additive_tian_systems.json",
        "nist-p224-additive-tian-systems-v1",
        "p224_additive_ladder.json",
        "nist-p224-additive-destination-ladder-v1",
        "p224_additive_root_",
        "nist-p224-additive-tian-roots-v1",
        "alternate_divisor_sha256",
    ),
    Family(
        "interpolation",
        "p224_interpolation_source_fixtures.json",
        "nist-p224-interpolation-source-fixtures-v1",
        "p224_interpolation_tian_systems.json",
        "nist-p224-interpolation-tian-systems-v1",
        "p224_interpolation_destination_orientation.json",
        "nist-p224-interpolation-destination-orientation-v1",
        "p224_interpolation_root_",
        "nist-p224-interpolation-tian-roots-v1",
        "alternate_divisor_sha256",
    ),
    Family(
        "weight_four_rational",
        "p224_weight_four_rational_source_fixtures.json",
        "nist-p224-weight-four-rational-source-fixtures-v1",
        "p224_weight_four_rational_tian_systems.json",
        "nist-p224-weight-four-rational-tian-systems-v1",
        "p224_weight_four_rational_destination_orientation.json",
        "nist-p224-weight-four-rational-destination-orientation-v1",
        "p224_weight_four_rational_root_",
        "nist-p224-weight-four-rational-tian-roots-v1",
        "new_alternate_divisor_sha256",
    ),
)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def json_digest(value) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode()).hexdigest()


def load_json(path: Path, expected_format: str):
    value = json.loads(path.read_text())
    if (
        value.get("format") != expected_format
        or value.get("curve") != "P-224"
        or value.get("standing") != "producer-unverified"
    ):
        raise ValueError(f"unqualified P-224 artifact: {path}")
    return value


def build_execution_receipt(log_path: Path, producer_commit: str):
    """Import the completed lift checks from a failed post-check finalizer."""
    lines = log_path.read_text().splitlines()
    checking = re.compile(
        r"^(additive|interpolation|weight_four_rational)/([^/]+)/"
        r"([0-9a-f]{12}): checking equations and rank$"
    )
    ranked = re.compile(
        r"^(additive|interpolation|weight_four_rational)/([^/]+)/"
        r"([0-9a-f]{12}): rank=6; checking Kummer image$"
    )
    accepted = re.compile(
        r"^(additive|interpolation|weight_four_rational)/([^/]+)/"
        r"(selected|inverse): accepted in ([0-9.]+)s cumulative$"
    )
    real = re.compile(r"^real ([0-9.]+)$")
    pending = {}
    ranked_keys = set()
    rows = []
    measured_wall_seconds = None
    for line in lines:
        match = checking.match(line)
        if match:
            family, fixture, prefix = match.groups()
            key = (family, fixture)
            if key in pending:
                raise ValueError(f"overlapping replay candidate for {key}")
            pending[key] = prefix
            continue
        match = ranked.match(line)
        if match:
            family, fixture, prefix = match.groups()
            key = (family, fixture)
            if pending.get(key) != prefix:
                raise ValueError(f"rank without matching candidate for {key}")
            ranked_keys.add((family, fixture, prefix))
            continue
        match = accepted.match(line)
        if match:
            family, fixture, orientation, elapsed = match.groups()
            key = (family, fixture)
            prefix = pending.pop(key, None)
            if prefix is None or (family, fixture, prefix) not in ranked_keys:
                raise ValueError(f"acceptance without rank for {key}")
            ranked_keys.remove((family, fixture, prefix))
            rows.append(
                {
                    "family": family,
                    "fixture": fixture,
                    "divisor_sha256_prefix": prefix,
                    "orientation": orientation,
                    "destination_jacobian_rank": 6,
                    "destination_kummer_reencoded": True,
                    "accepted_cumulative_seconds": float(elapsed),
                }
            )
            continue
        match = real.match(line)
        if match:
            measured_wall_seconds = float(match.group(1))

    keys = {
        (row["family"], row["fixture"], row["orientation"]) for row in rows
    }
    pair_keys = {(row["family"], row["fixture"]) for row in rows}
    finalizer_failure = any(
        "field_linear_form" in line for line in lines
    ) and any("AttributeError" in line for line in lines)
    if (
        pending
        or ranked_keys
        or len(rows) != 46
        or len(keys) != 46
        or len(pair_keys) != 23
        or measured_wall_seconds is None
        or not finalizer_failure
    ):
        raise ValueError("execution log is not the completed 46-lift diagnostic")
    return {
        "format": "nist-p224-tian-sign-execution-receipt-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "source_log_sha256": sha256(log_path),
        "producer_commit": producer_commit,
        "measured_wall_seconds": measured_wall_seconds,
        "lift_checks": rows,
        "checks": {
            "all_46_lifts_reached_rank_six": True,
            "all_46_destination_kummer_images_reencoded": True,
            "all_23_fixtures_have_selected_and_inverse_acceptances": True,
            "failure_occurred_only_in_post_check_separator_finalizer": True,
            "certificate_artifact_was_not_emitted_by_source_run": True,
        },
        "scope": (
            "producer log receipt for 46 completed local-rank and destination-"
            "Kummer checks before a post-check finalizer failure; not an "
            "independent verification or certificate artifact"
        ),
    }


def rank(rows, width: int) -> int:
    matrix = [list(row) for row in rows]
    result = 0
    for column in range(width):
        pivot = next(
            (
                index
                for index in range(result, len(matrix))
                if matrix[index][column]
            ),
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


class Jet:
    """A field value with six exact first partial derivatives."""

    __slots__ = ("field", "value", "gradient")

    def __init__(self, field, value, gradient):
        self.field = field
        self.value = field.e(value)
        self.gradient = tuple(field.e(entry) for entry in gradient)

    @classmethod
    def constant(cls, field, value, width=6):
        return cls(field, value, [field.zero] * width)

    @classmethod
    def variable(cls, field, value, index, width=6):
        gradient = [field.zero] * width
        gradient[index] = field.one
        return cls(field, value, gradient)

    def _coerce(self, other):
        if isinstance(other, Jet):
            if other.field is not self.field:
                raise TypeError("jet field mismatch")
            return other
        return Jet.constant(self.field, other, len(self.gradient))

    def __add__(self, other):
        other = self._coerce(other)
        return Jet(
            self.field,
            self.value + other.value,
            [left + right for left, right in zip(self.gradient, other.gradient)],
        )

    __radd__ = __add__

    def __neg__(self):
        return Jet(self.field, -self.value, [-entry for entry in self.gradient])

    def __sub__(self, other):
        return self + (-self._coerce(other))

    def __rsub__(self, other):
        return self._coerce(other) - self

    def __mul__(self, other):
        other = self._coerce(other)
        return Jet(
            self.field,
            self.value * other.value,
            [
                left * other.value + self.value * right
                for left, right in zip(self.gradient, other.gradient)
            ],
        )

    __rmul__ = __mul__

    def __pow__(self, exponent):
        if exponent < 0:
            raise ValueError("negative jet exponent")
        result = Jet.constant(self.field, 1, len(self.gradient))
        base = self
        while exponent:
            if exponent & 1:
                result *= base
            base *= base
            exponent >>= 1
        return result


def sequence_add(left, right, zero):
    size = max(len(left), len(right))
    return [
        (left[index] if index < len(left) else zero)
        + (right[index] if index < len(right) else zero)
        for index in range(size)
    ]


def sequence_mul(left, right, zero):
    out = [zero for _ in range(len(left) + len(right) - 1)]
    for left_index, left_value in enumerate(left):
        for right_index, right_value in enumerate(right):
            out[left_index + right_index] += left_value * right_value
    return out


def sequence_shift(values, degree, zero):
    return [zero] * degree + list(values)


class LocalSymmetricEvaluator:
    """Evaluate Tian's symmetric system and Jacobian without expansion."""

    def __init__(self, target, labels, functions, r2):
        self.target = target
        self.field = target.field
        self.labels = labels
        self.functions = functions
        self.r2 = r2

    def evaluate(self, coordinates, pivot, normalized):
        field = self.field
        variables = [
            Jet.variable(field, value, index)
            for index, value in enumerate(coordinates)
        ]
        s1, s2, s3, v0, v1, v2 = variables
        zero = Jet.constant(field, 0)
        one = Jet.constant(field, 1)
        y = [v0, v1, v2]
        ell = [-v0 * self.r2, one - v1 * self.r2, -v2 * self.r2]
        ell_squared = sequence_mul(ell, ell, zero)
        point_basis = [
            [one],
            [zero, one],
            [zero, zero, one],
            y,
            sequence_mul(y, y, zero),
            sequence_shift(y, 1, zero),
            sequence_shift(ell_squared, 1, zero),
            sequence_mul(y, ell_squared, zero),
        ]

        power_remainders = [
            [one, zero, zero],
            [zero, one, zero],
            [zero, zero, one],
        ]
        for _ in range(3, 19):
            c0, c1, c2 = power_remainders[-1]
            power_remainders.append(
                [c2 * s3, c0 - c2 * s2, c1 + c2 * s1]
            )
        p1 = s1
        p2 = s1 * s1 - s2 * 2
        power_sums = [
            remainder[0] * 3 + remainder[1] * p1 + remainder[2] * p2
            for remainder in power_remainders
        ]

        def trace(polynomial):
            if len(polynomial) > len(power_sums):
                raise ValueError("trace degree exceeds the power-sum table")
            value = zero
            for coefficient, power_sum in zip(polynomial, power_sums):
                value += coefficient * power_sum
            return value

        traces = [trace(polynomial) for polynomial in point_basis]
        symmetric_values = []
        for left, middle, right in self.labels:
            a, b, c = (
                point_basis[left],
                point_basis[middle],
                point_basis[right],
            )
            ab = sequence_mul(a, b, zero)
            ac = sequence_mul(a, c, zero)
            bc = sequence_mul(b, c, zero)
            abc = sequence_mul(ab, c, zero)
            value = traces[left] * traces[middle] * traces[right]
            value -= trace(ab) * traces[right]
            value -= trace(ac) * traces[middle]
            value -= trace(bc) * traces[left]
            value += trace(abc) * 2
            symmetric_values.append(value)

        h_values = []
        for coefficients in self.functions:
            value = zero
            for coefficient, symmetric_value in zip(
                coefficients, symmetric_values
            ):
                value += symmetric_value * coefficient
            h_values.append(value)

        curve = [zero]
        for (x_degree, y_degree, _), coefficient in self.target.quartic.items():
            monomial = sequence_shift([one], x_degree, zero)
            for _ in range(y_degree):
                monomial = sequence_mul(monomial, y, zero)
            curve = sequence_add(
                curve,
                [entry * coefficient for entry in monomial],
                zero,
            )
        curve_remainders = [zero, zero, zero]
        for coefficient, remainder in zip(curve, power_remainders):
            for index in range(3):
                curve_remainders[index] += coefficient * remainder[index]

        equations = list(curve_remainders)
        equations.extend(
            h_values[index] - h_values[pivot] * normalized[index]
            for index in range(8)
            if index != pivot
        )
        if len(equations) != 10:
            raise AssertionError("ten non-localization equations required")
        if any(equation.value for equation in equations):
            first = next(
                index for index, equation in enumerate(equations) if equation.value
            )
            raise ValueError(f"root fails equation {first}")

        discriminant = (
            s1**2 * s2**2
            - s2**3 * 4
            - s1**3 * s3 * 4
            - s3**2 * 27
            + s1 * s2 * s3 * 18
        )
        return {
            "h_values": [entry.value for entry in h_values],
            "discriminant": discriminant.value,
            "jacobian_rank": rank(
                [entry.gradient for entry in equations], 6
            ),
        }


def value_and_gradient(polynomial, values, variable_count: int = 6):
    """Evaluate a sparse polynomial and its first derivatives in one pass."""
    field = polynomial.field
    powers = []
    for index, value in enumerate(values):
        maximum = max(
            (exponent[index] for exponent in polynomial.terms), default=0
        )
        row = [field.one]
        for _ in range(maximum):
            row.append(row[-1] * value)
        powers.append(row)

    result = field.zero
    gradient = [field.zero for _ in range(variable_count)]
    for exponent, coefficient in polynomial.terms.items():
        coefficient = field.e(coefficient)
        factors = [
            powers[index][power] for index, power in enumerate(exponent)
        ]
        prefix = [field.one]
        for factor in factors:
            prefix.append(prefix[-1] * factor)
        suffix = [field.one for _ in range(len(factors) + 1)]
        for index in range(len(factors) - 1, -1, -1):
            suffix[index] = factors[index] * suffix[index + 1]
        result += coefficient * prefix[-1]
        for variable in range(variable_count):
            multiplicity = exponent[variable]
            if not multiplicity:
                continue
            gradient[variable] += (
                coefficient
                * field.e(multiplicity)
                * prefix[variable]
                * powers[variable][multiplicity - 1]
                * suffix[variable + 1]
            )
    return result, gradient


def field_linear_form(coefficients, coordinates):
    result = coordinates[0] - coordinates[0]
    for coefficient, coordinate in zip(coefficients, coordinates):
        result += coordinate * coefficient
    return result


def separator_candidates():
    for index in range(6):
        coefficients = [0] * 6
        coefficients[index] = 1
        yield {
            "kind": "coordinate_projection",
            "name": COORDINATES[index],
            "parameter": None,
            "coefficients": coefficients,
        }
    for parameter in range(1, 116):
        yield {
            "kind": "moment_curve",
            "name": f"L_{parameter}",
            "parameter": parameter,
            "coefficients": [parameter**power for power in range(6)],
        }


def choose_separator(pairs):
    for index, candidate in enumerate(separator_candidates()):
        differences = [
            field_linear_form(candidate["coefficients"], selected)
            - field_linear_form(candidate["coefficients"], inverse)
            for selected, inverse in pairs
        ]
        if all(differences):
            return index, candidate, differences
    raise AssertionError("the frozen separator search did not distinguish every pair")


def build_shared_context(bridge_path: Path, direct_theta_replay: bool):
    bridge_json = json.loads(bridge_path.read_text())
    if (
        bridge_json.get("format") != "nist-p224-destination-weil-bridge-v1"
        or bridge_json.get("curve") != "P-224"
        or bridge_json.get("fit_rank") != 8
        or bridge_json.get("row_point_source") != "generic-quartic-points-v1"
    ):
        raise ValueError("expected the accepted generic-point P-224 bridge")
    setup, target, labels, functions, r2, base_hashes = bridge.load_p224()
    _points, generic_sha256 = bridge.load_p224_generic_points(target, base_hashes)
    expected_hashes = dict(base_hashes)
    expected_hashes["p224_generic_quartic_points.json"] = generic_sha256
    if bridge_json.get("input_sha256") != expected_hashes:
        raise ValueError("P-224 bridge input hashes changed")
    result = {
        "target": target,
        "labels": labels,
        "functions": functions,
        "r2": r2,
    }
    if direct_theta_replay:
        engine = bridge.ft.P224ThetaEngine(setup)
        result.update(
            {
                "engine": engine,
                "quotient": engine.quotient_theta_data(),
                "theta_null": lift.decode_vector(
                    bridge_json["theta_null"], target.field
                ),
                "matrix": [
                    lift.decode_vector(row, target.field)
                    for row in bridge_json["good_from_kummer"]
                ],
            }
        )
    return result


def build_context(shared, fixture, system_row, receipt_mode: bool):
    encoded = fixture.get("source_argument")
    if fixture.get("source_argument_sha256") != json_digest(encoded):
        raise ValueError("source argument digest mismatch")
    if receipt_mode:
        return {
            "source_kummer": lift.decode_vector(
                system_row["source_kummer"], shared["target"].field
            ),
            "pivot": system_row["pivot"],
            "normalized": lift.decode_vector(
                system_row["normalized_good_image"], shared["target"].field
            ),
        }
    argument = additive.decode_argument(encoded, shared["target"].field)
    source_kummer = lift.source_kummer(
        shared["engine"], shared["quotient"], shared["theta_null"], argument
    )
    source_image = bridge.apply_bridge(
        shared["matrix"], source_kummer, shared["target"].field
    )
    pivot, normalized = lift.normalize(source_image)
    return {
        "source_kummer": source_kummer,
        "source_image": source_image,
        "pivot": pivot,
        "normalized": normalized,
    }


def validate_root_census(root, fixture_name: str):
    if (
        root.get("fixture") != fixture_name
        or root.get("root_count") != 12
        or root.get("quotient_dimension") != 12
        or not all(root.get("checks", {}).values())
        or not root.get("checks", {}).get("two_six_permutation_orbits")
    ):
        raise ValueError(f"unqualified root census for {fixture_name}")
    orbits = root.get("divisor_orbits", [])
    if len(orbits) != 2:
        raise ValueError(f"{fixture_name} does not have two divisor orbits")
    indices = []
    for orbit in orbits:
        row = orbit.get("ordered_root_indices")
        if not isinstance(row, list) or len(row) != 6 or len(set(row)) != 6:
            raise ValueError(f"{fixture_name} malformed six-permutation orbit")
        indices.extend(row)
    if sorted(indices) != list(range(1, 13)):
        raise ValueError(f"{fixture_name} root indices do not partition 1..12")
    return orbits


def build_certificate(
    artifacts_dir: Path,
    symbolic_graph_path: Path,
    protocol_path: Path,
    replay_receipt_path: Path | None = None,
    local_cache_dir: Path | None = None,
    progress=None,
):
    report = progress or (lambda _message: None)
    started = time.monotonic()
    if local_cache_dir is not None:
        local_cache_dir.mkdir(parents=True, exist_ok=True)
    bridge_path = artifacts_dir / "p224_destination_weil_bridge.json"
    additive_source_path = artifacts_dir / "p224_additive_source_fixtures.json"
    symbolic_graph = load_json(
        symbolic_graph_path, "nist-p224-symbolic-tian-graph-presentation-v1"
    )
    if (
        not all(symbolic_graph.get("checks", {}).values())
        or not symbolic_graph.get("factorized_main_chart_graph_presented")
        or symbolic_graph.get("symbolic_global_map_verified")
    ):
        raise ValueError("symbolic graph does not preserve the expected boundary")

    replay_receipt = None
    receipt_rows = {}
    if replay_receipt_path is not None:
        replay_receipt = load_json(
            replay_receipt_path,
            "nist-p224-tian-sign-execution-receipt-v1",
        )
        if not all(replay_receipt.get("checks", {}).values()):
            raise ValueError("execution receipt contains a failed check")
        receipt_rows = {
            (row["family"], row["fixture"], row["orientation"]): row
            for row in replay_receipt.get("lift_checks", [])
        }
        if len(receipt_rows) != 46:
            raise ValueError("execution receipt does not contain 46 unique lifts")

    shared = build_shared_context(
        bridge_path, direct_theta_replay=replay_receipt is None
    )
    target = shared["target"]
    field = target.field
    symmetric_system = LocalSymmetricEvaluator(
        target, shared["labels"], shared["functions"], shared["r2"]
    )
    even = None
    if replay_receipt is None:
        theta = bridge.normalized_theta_constants(
            shared["engine"], shared["quotient"]
        )
        even = bridge.EvenKummer(target, theta)
    report(f"initialized exact P-224 context in {time.monotonic() - started:.3f}s")

    input_hashes = {
        protocol_path.name: sha256(protocol_path),
        symbolic_graph_path.name: sha256(symbolic_graph_path),
        bridge_path.name: sha256(bridge_path),
    }
    if replay_receipt_path is not None:
        input_hashes[replay_receipt_path.name] = sha256(replay_receipt_path)
    fixtures = []
    coordinate_pairs = []
    pair_rows = []
    total_ordered_roots = 0
    consumed_receipts = set()

    for family in FAMILIES:
        source_path = artifacts_dir / family.source_file
        systems_path = artifacts_dir / family.systems_file
        orientation_path = artifacts_dir / family.orientation_file
        source = load_json(source_path, family.source_format)
        systems = load_json(systems_path, family.systems_format)
        orientation = load_json(orientation_path, family.orientation_format)
        input_hashes[source_path.name] = sha256(source_path)
        input_hashes[systems_path.name] = sha256(systems_path)
        input_hashes[orientation_path.name] = sha256(orientation_path)

        if not all(source.get("checks", {}).values()):
            raise ValueError(f"{family.name} source fixtures are not qualified")
        if (
            systems.get("bridge_sha256") != sha256(bridge_path)
            or systems.get(
                "fixtures_sha256"
                if family.name == "additive"
                else "source_fixtures_sha256"
            )
            != sha256(source_path)
        ):
            raise ValueError(f"{family.name} system input binding changed")
        if not all(orientation.get("checks", {}).values()):
            raise ValueError(f"{family.name} orientation is not qualified")

        source_rows = {
            row.get("name"): row for row in source.get("fixtures", [])
        }
        system_rows = {
            row.get("name"): row for row in systems.get("systems", [])
        }
        if (
            None in source_rows
            or None in system_rows
            or len(source_rows) != len(source.get("fixtures", []))
            or len(system_rows) != len(systems.get("systems", []))
            or set(source_rows) != set(system_rows)
        ):
            raise ValueError(f"{family.name} fixture/system set mismatch")

        oriented = orientation.get("orientation", {})
        selected = oriented.get("selected_divisor_sha256", {})
        alternate = oriented.get(family.alternate_key, {})
        if not set(system_rows).issubset(selected) or not set(
            system_rows
        ).issubset(alternate):
            raise ValueError(f"{family.name} orientation set mismatch")

        for name, system_row in system_rows.items():
            report(f"{family.name}/{name}: rebuilding source system")
            context = build_context(
                shared,
                source_rows[name],
                system_row,
                receipt_mode=replay_receipt is not None,
            )
            if (
                context["pivot"] != system_row.get("pivot")
                or bridge.encode(context["source_kummer"])
                != system_row.get("source_kummer")
                or bridge.encode(context["normalized"])
                != system_row.get("normalized_good_image")
            ):
                raise ValueError(f"{family.name}/{name} source system changed")
            pivot = context["pivot"]
            normalized = context["normalized"]

            root_path = artifacts_dir / f"{family.root_prefix}{name.lower()}.json"
            root = load_json(root_path, family.root_format)
            input_hashes[root_path.name] = sha256(root_path)
            if (
                root.get("systems_sha256") != sha256(systems_path)
                or root.get("system_sha256") != system_row.get("system_sha256")
                or root.get("source_argument_sha256")
                != source_rows[name].get("source_argument_sha256")
            ):
                raise ValueError(f"{family.name}/{name} root binding changed")
            orbits = validate_root_census(root, name)
            total_ordered_roots += root["root_count"]

            candidates = []
            decoded = {}
            for orbit in orbits:
                encoded_divisor = orbit.get("representative_divisor")
                divisor_digest = orbit.get("divisor_sha256")
                if json_digest(encoded_divisor) != divisor_digest:
                    raise ValueError(f"{family.name}/{name} divisor digest mismatch")
                divisor = ladder.decode_divisor(encoded_divisor, field)
                target.check(divisor, 3)
                coordinates = ladder.symmetric_coordinates(divisor, field)
                if ladder.divisor_from_symmetric(coordinates, field) != divisor:
                    raise AssertionError(f"{family.name}/{name} divisor round trip failed")
                if divisor_digest == selected[name]:
                    orientation_label = "selected"
                elif divisor_digest == alternate[name]:
                    orientation_label = "inverse"
                else:
                    raise ValueError(
                        f"{family.name}/{name} root is absent from orientation receipt"
                    )
                report(
                    f"{family.name}/{name}/{divisor_digest[:12]}: "
                    "checking equations and rank"
                )

                local_binding = json_digest(
                    {
                        "producer_sha256": sha256(Path(__file__)),
                        "protocol_sha256": sha256(protocol_path),
                        "replay_receipt_sha256": (
                            sha256(replay_receipt_path)
                            if replay_receipt_path is not None
                            else None
                        ),
                        "root_artifact_sha256": sha256(root_path),
                        "family": family.name,
                        "fixture": name,
                        "divisor_sha256": divisor_digest,
                        "pivot": pivot,
                        "normalized_good_image": bridge.encode(normalized),
                    }
                )
                cache_path = (
                    local_cache_dir
                    / f"{family.name}-{name.lower()}-{divisor_digest[:12]}.json"
                    if local_cache_dir is not None
                    else None
                )
                cached = None
                if cache_path is not None and cache_path.exists():
                    candidate_cache = json.loads(cache_path.read_text())
                    if (
                        candidate_cache.get("format")
                        == "nist-p224-tian-local-replay-cache-v1"
                        and candidate_cache.get("binding_sha256") == local_binding
                        and candidate_cache.get("destination_jacobian_rank") == 6
                    ):
                        cached = candidate_cache
                if cached is None:
                    local = symmetric_system.evaluate(
                        coordinates, pivot, normalized
                    )
                    if cache_path is not None:
                        cache_payload = {
                            "format": "nist-p224-tian-local-replay-cache-v1",
                            "binding_sha256": local_binding,
                            "discriminant": bridge.encode(local["discriminant"]),
                            "h_values": bridge.encode(local["h_values"]),
                            "destination_jacobian_rank": local["jacobian_rank"],
                        }
                        temporary = cache_path.with_suffix(".tmp")
                        temporary.write_text(
                            json.dumps(cache_payload, indent=2, sort_keys=True)
                            + "\n"
                        )
                        temporary.replace(cache_path)
                else:
                    report(
                        f"{family.name}/{name}/{divisor_digest[:12]}: "
                        "loaded hash-bound local replay cache"
                    )
                    local = {
                        "discriminant": bridge.decode_p224(
                            cached["discriminant"], field
                        ),
                        "h_values": lift.decode_vector(
                            cached["h_values"], field
                        ),
                        "jacobian_rank": cached[
                            "destination_jacobian_rank"
                        ],
                    }
                discriminant = local["discriminant"]
                v2 = coordinates[5]
                pivot_value = local["h_values"][pivot]
                saturation = (
                    pivot_value * pivot_value * v2 * v2 * discriminant
                )
                if not discriminant or not v2 or not pivot_value or not saturation:
                    raise ValueError(f"{family.name}/{name} leaves the main chart")
                if saturation * saturation.inverse() != field.one:
                    raise AssertionError(
                        f"{family.name}/{name} localization equation changed"
                    )

                h_values = local["h_values"]
                h_pivot, h_normalized = lift.normalize(h_values)
                if h_pivot != pivot or bridge.encode(h_normalized) != bridge.encode(
                    normalized
                ):
                    raise AssertionError(
                        f"{family.name}/{name} projective good image changed"
                    )
                local_rank = local["jacobian_rank"]
                if local_rank != 6:
                    raise ValueError(
                        f"{family.name}/{name} has destination Jacobian rank {local_rank}"
                    )
                report(
                    f"{family.name}/{name}/{divisor_digest[:12]}: "
                    f"rank={local_rank}; checking Kummer image"
                )
                if replay_receipt is None:
                    destination_kummer = even.coordinates(even.values(divisor))
                    if not bridge.projective_equal(
                        destination_kummer, context["source_kummer"]
                    ):
                        raise AssertionError(
                            f"{family.name}/{name} destination Kummer image changed"
                        )
                else:
                    receipt_key = (family.name, name, orientation_label)
                    receipt_row = receipt_rows.get(receipt_key)
                    if (
                        receipt_row is None
                        or receipt_row.get("divisor_sha256_prefix")
                        != divisor_digest[:12]
                        or receipt_row.get("destination_jacobian_rank") != 6
                        or not receipt_row.get("destination_kummer_reencoded")
                    ):
                        raise ValueError(
                            f"{family.name}/{name} execution receipt mismatch"
                        )
                    consumed_receipts.add(receipt_key)
                    destination_kummer = context["source_kummer"]
                _kummer_pivot, normalized_destination_kummer = lift.normalize(
                    destination_kummer
                )

                if orientation_label in decoded:
                    raise ValueError(f"{family.name}/{name} duplicate orientation")
                decoded[orientation_label] = coordinates
                report(
                    f"{family.name}/{name}/{orientation_label}: accepted in "
                    f"{time.monotonic() - started:.3f}s cumulative"
                )
                candidates.append(
                    {
                        "divisor_sha256": divisor_digest,
                        "orientation": orientation_label,
                        "symmetric_coordinates_sha256": json_digest(
                            bridge.encode(coordinates)
                        ),
                        "chart_factor_product_sha256": json_digest(
                            bridge.encode(discriminant * v2 * pivot_value)
                        ),
                        "normalized_good_image_sha256": json_digest(
                            bridge.encode(h_normalized)
                        ),
                        "destination_kummer_sha256": json_digest(
                            bridge.encode(normalized_destination_kummer)
                        ),
                        "destination_jacobian_rank": local_rank,
                        "equation_count": 11,
                    }
                )

            if set(decoded) != {"selected", "inverse"}:
                raise ValueError(f"{family.name}/{name} lacks one oriented pair")
            if decoded["selected"] == decoded["inverse"]:
                raise ValueError(f"{family.name}/{name} pair collapsed")
            coordinate_pairs.append((decoded["selected"], decoded["inverse"]))
            pair_rows.append((len(fixtures), candidates))
            fixtures.append(
                {
                    "family": family.name,
                    "name": name,
                    "source_argument_sha256": source_rows[name][
                        "source_argument_sha256"
                    ],
                    "ordered_system_sha256": system_row["system_sha256"],
                    "root_artifact": root_path.name,
                    "root_artifact_sha256": sha256(root_path),
                    "reported_quotient_dimension": root["quotient_dimension"],
                    "ordered_root_count": root["root_count"],
                    "permutation_orbit_sizes": [
                        len(orbit["ordered_root_indices"]) for orbit in orbits
                    ],
                    "candidates": sorted(
                        candidates, key=lambda row: row["orientation"]
                    ),
                }
            )

    if replay_receipt is not None and consumed_receipts != set(receipt_rows):
        raise ValueError("execution receipt contains an unconsumed lift")

    separator_index, separator, differences = choose_separator(coordinate_pairs)
    for fixture, candidates, difference in zip(fixtures, pair_rows, differences):
        _fixture_index, candidate_rows = candidates
        selected_coordinates, inverse_coordinates = coordinate_pairs[_fixture_index]
        selected_value = field_linear_form(
            separator["coefficients"], selected_coordinates
        )
        inverse_value = field_linear_form(
            separator["coefficients"], inverse_coordinates
        )
        if selected_value - inverse_value != difference or not difference:
            raise AssertionError("separator replay changed")
        candidate_by_orientation = {
            row["orientation"]: row for row in candidate_rows
        }
        candidate_by_orientation["selected"]["separator_value_sha256"] = (
            json_digest(bridge.encode(selected_value))
        )
        candidate_by_orientation["inverse"]["separator_value_sha256"] = (
            json_digest(bridge.encode(inverse_value))
        )
        fixture["centered_separator_difference_sha256"] = json_digest(
            bridge.encode(difference)
        )
        fixture["orientation_swap_difference_sha256"] = json_digest(
            bridge.encode(-difference)
        )
        fixture["orientation_swap_negates_difference"] = (
            -difference != difference and difference + (-difference) == field.zero
        )

    if not all(
        row["orientation_swap_negates_difference"] for row in fixtures
    ):
        raise AssertionError("orientation mutation did not negate every separator")

    result = {
        "format": "nist-p224-tian-sign-obstruction-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "input_sha256": dict(sorted(input_hashes.items())),
        "execution_receipt": (
            {
                "mode": "hash-bound completed diagnostic replay",
                "source": replay_receipt_path.name,
                "source_log_sha256": replay_receipt["source_log_sha256"],
                "producer_commit": replay_receipt["producer_commit"],
                "measured_wall_seconds": replay_receipt[
                    "measured_wall_seconds"
                ],
                "source_theta_and_destination_kummer_checks_imported": True,
                "local_equations_ranks_chart_and_separator_recomputed": True,
            }
            if replay_receipt is not None
            else {
                "mode": "direct replay",
                "source_theta_and_destination_kummer_checks_imported": False,
                "local_equations_ranks_chart_and_separator_recomputed": True,
            }
        ),
        "localized_graph": {
            "source": symbolic_graph_path.name,
            "coordinate_model": {
                "coordinates": list(COORDINATES),
                "U": "X^3-s1*X^2+s2*X-s3",
                "V": "v0+v1*X+v2*X^2",
            },
            "equations": {
                "curve_remainders": 3,
                "projective_tian_relations": 7,
                "rabinowitsch_localization": 1,
                "evaluation": "exact straight-line first-order jets",
            },
            "regular_when": "disc(U)*v2*h_pivot*G_pivot != 0",
        },
        "finite_fiber_certificate": {
            "fixture_count": len(fixtures),
            "ordered_root_count": total_ordered_roots,
            "signed_lift_count": 2 * len(fixtures),
            "all_reported_quotient_dimensions": sorted(
                {row["reported_quotient_dimension"] for row in fixtures}
            ),
            "all_permutation_orbit_sizes": sorted(
                {
                    size
                    for row in fixtures
                    for size in row["permutation_orbit_sizes"]
                }
            ),
            "destination_jacobian_rank": 6,
            "fixtures": fixtures,
        },
        "finite_orientation_separator": {
            "candidate_index": separator_index,
            **separator,
            "field": "accepted P-224 degree-six coefficient field",
            "separates_all_retained_pairs": True,
            "pair_count": len(fixtures),
            "orientation_swap_preserves_unordered_graph": True,
            "orientation_swap_negates_all_centered_values": True,
            "global_odd_section_constructed": False,
            "scope": "one scalar separates each retained finite pair; no rational global odd section is inferred",
        },
        "checks": {
            "all_input_hashes_bound": True,
            "all_root_artifacts_report_dimension_twelve": True,
            "all_276_ordered_roots_partition_into_two_six_permutation_orbits": True,
            "all_46_divisors_lie_on_the_accepted_quartic": True,
            "all_46_symmetric_lifts_satisfy_eleven_equations": True,
            "all_46_lifts_lie_on_the_current_localization": True,
            "all_46_good_images_reencode": True,
            "all_46_destination_kummer_images_reencode": True,
            "all_46_destination_jacobians_have_rank_six": True,
            "all_23_selected_inverse_pairs_are_distinct": True,
            "one_frozen_scalar_separator_distinguishes_all_23_pairs": True,
            "orientation_swap_mutation_negates_all_23_centered_values": True,
            "execution_receipt_acceptances_bound_when_used": True,
        },
        "claims": {
            "retained_localized_two_lift_fibers_replayed": True,
            "retained_localized_lifts_are_reduced": True,
            "finite_orientation_datum_identified": True,
            "expensive_kummer_replay_imported_from_execution_receipt": (
                replay_receipt is not None
            ),
            "groebner_root_census_independently_recomputed": False,
            "generic_degree_two_globally_verified": False,
            "expanded_groebner_saturation_computed": False,
            "global_odd_section_constructed": False,
            "generic_sign_selected": False,
            "exceptional_atlas_constructed": False,
            "symbolic_global_map_verified": False,
            "polarized_dual_composition_verified": False,
            "complexity_reduction_established": False,
        },
        "next_obligation": (
            "construct and verify a rational odd section compatible with the "
            "level-2 graph, or an equivalent signed group-law chart; then cover "
            "disc(U)*v2*h_pivot*G_pivot=0 before implementing the transpose"
        ),
        "scope": (
            "exact replay of 23 retained localized two-lift fibers, rank-six "
            "reducedness at all 46 lifts, and a finite orientation separator; "
            "when an execution receipt is named, the source-theta and destination-"
            "Kummer comparisons come from its hash-bound completed diagnostic run "
            "while local equations, ranks, charts, and separator are recomputed; "
            "the Groebner census remains producer-supplied and no generic sign, "
            "global map, exceptional atlas, transpose, DLP reduction, or speed "
            "claim is made"
        ),
    }
    if len(fixtures) != 23 or total_ordered_roots != 276:
        raise AssertionError("the retained 23-fixture batch is incomplete")
    if not all(result["checks"].values()):
        raise AssertionError("sign-obstruction certificate has a failed check")
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--import-replay-log", type=Path)
    parser.add_argument("--producer-commit")
    parser.add_argument("--receipt-out", type=Path)
    parser.add_argument(
        "--artifacts",
        type=Path,
        default=ROOT / "artifacts",
    )
    parser.add_argument(
        "--symbolic-graph",
        type=Path,
        default=ROOT / "artifacts" / "p224_symbolic_tian_graph.json",
    )
    parser.add_argument(
        "--protocol",
        type=Path,
        default=ROOT / "TIAN_SIGN_OBSTRUCTION_PROTOCOL.md",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=ROOT / "artifacts" / "p224_tian_sign_obstruction.json",
    )
    parser.add_argument("--replay-receipt", type=Path)
    parser.add_argument("--local-cache-dir", type=Path)
    parser.add_argument("--progress", action="store_true")
    args = parser.parse_args()
    if args.import_replay_log is not None:
        if args.producer_commit is None or args.receipt_out is None:
            parser.error(
                "--import-replay-log requires --producer-commit and --receipt-out"
            )
        receipt = build_execution_receipt(
            args.import_replay_log, args.producer_commit
        )
        args.receipt_out.write_text(
            json.dumps(receipt, indent=2, sort_keys=True) + "\n"
        )
        print(json.dumps(receipt, indent=2, sort_keys=True))
        return
    result = build_certificate(
        args.artifacts,
        args.symbolic_graph,
        args.protocol,
        replay_receipt_path=args.replay_receipt,
        local_cache_dir=args.local_cache_dir,
        progress=(
            (lambda message: print(message, file=sys.stderr, flush=True))
            if args.progress
            else None
        ),
    )
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

