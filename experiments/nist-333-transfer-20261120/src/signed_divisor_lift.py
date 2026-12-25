#!/usr/bin/env python3
"""Build and qualify Tian's saturated eleven-polynomial P-256 lift system.

Known destination triples qualify the equations.  The source-image system is
emitted losslessly, but a signed source-image divisor is not claimed until an
exact root is supplied and re-encoded.  See SIGNED_LIFT_PROTOCOL.md.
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
    "destination_weil_bridge", ROOT / "src" / "destination_weil_bridge.py"
)
bridge = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["destination_weil_bridge"] = bridge
SPEC.loader.exec_module(bridge)


class MPoly:
    """Sparse polynomial in x1,y1,x2,y2,x3,y3,t over the working field."""

    variables = 7

    def __init__(self, field, terms=None):
        self.field = field
        self.terms = {}
        for exponent, coefficient in (terms or {}).items():
            self.add(exponent, coefficient)

    @classmethod
    def constant(cls, field, value):
        value = field.e(value)
        return cls(field, {(0,) * cls.variables: value} if value else {})

    @classmethod
    def variable(cls, field, index):
        exponent = [0] * cls.variables
        exponent[index] = 1
        return cls(field, {tuple(exponent): field.one})

    def add(self, exponent, coefficient):
        coefficient = self.field.e(coefficient)
        if not coefficient:
            return
        value = self.terms.get(tuple(exponent), self.field.zero) + coefficient
        if value:
            self.terms[tuple(exponent)] = value
        else:
            self.terms.pop(tuple(exponent), None)

    def __add__(self, other):
        other = other if isinstance(other, MPoly) else MPoly.constant(self.field, other)
        out = MPoly(self.field, self.terms)
        for exponent, coefficient in other.terms.items():
            out.add(exponent, coefficient)
        return out

    __radd__ = __add__

    def __neg__(self):
        return self.scale(-1)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return MPoly.constant(self.field, other) - self

    def __mul__(self, other):
        other = other if isinstance(other, MPoly) else MPoly.constant(self.field, other)
        out = MPoly(self.field)
        for left, a in self.terms.items():
            for right, b in other.terms.items():
                out.add(tuple(x + y for x, y in zip(left, right)), a * b)
        return out

    __rmul__ = __mul__

    def __pow__(self, exponent):
        out = MPoly.constant(self.field, 1)
        for _ in range(exponent):
            out *= self
        return out

    def scale(self, value):
        value = self.field.e(value)
        return MPoly(self.field, {e: value * c for e, c in self.terms.items()})

    def evaluate(self, values, evaluation_field=None):
        evaluation_field = evaluation_field or self.field
        powers = []
        for value in values:
            row = [evaluation_field.one]
            maximum = max((e[len(powers)] for e in self.terms), default=0)
            for _ in range(maximum):
                row.append(row[-1] * value)
            powers.append(row)
        result = evaluation_field.zero
        for exponent, coefficient in self.terms.items():
            value = evaluation_field.e(coefficient)
            for index, power in enumerate(exponent):
                value *= powers[index][power]
            result += value
        return result

    def encoded_terms(self):
        return [
            {"exponents": list(exponent), "coefficient": bridge.encode(coefficient)}
            for exponent, coefficient in sorted(self.terms.items())
        ]


def decode(value, field):
    if isinstance(value, list) and hasattr(field, "modulus") and hasattr(field, "base"):
        return field.e([decode(coefficient, field.base) for coefficient in value])
    if isinstance(value, dict):
        base = field.base
        a = base.e([int(x, 16) for x in value["a"]])
        b = base.e([int(x, 16) for x in value["b"]])
        return field.e(a, b)
    if isinstance(value, str):
        return field.e(int(value, 16))
    if isinstance(value, int):
        return field.e(value)
    raise TypeError(f"unsupported field encoding: {type(value)!r}")


def decode_vector(values, field):
    return [decode(value, field) for value in values]


def normalize(values):
    pivot = next((index for index, value in enumerate(values) if value), None)
    if pivot is None:
        raise ZeroDivisionError("zero projective image")
    inverse = values[pivot].inverse()
    return pivot, [value * inverse for value in values]


class LiftSystem:
    def __init__(self, target, labels, functions, r2):
        self.field, self.target = target.field, target
        self.x = [MPoly.variable(self.field, 2 * i) for i in range(3)]
        self.y = [MPoly.variable(self.field, 2 * i + 1) for i in range(3)]
        self.t = MPoly.variable(self.field, 6)
        basis = []
        for x, y in zip(self.x, self.y):
            ell = x - y.scale(r2)
            basis.append([MPoly.constant(self.field, 1), x, x * x, y, y * y, x * y, x * ell * ell, y * ell * ell])
        symmetric = []
        for label in labels:
            value = MPoly.constant(self.field, 0)
            for permutation in itertools.permutations(label):
                value += basis[0][permutation[0]] * basis[1][permutation[1]] * basis[2][permutation[2]]
            symmetric.append(value)
        self.h = []
        for coefficients in functions:
            value = MPoly.constant(self.field, 0)
            for coefficient, polynomial in zip(coefficients, symmetric):
                value += polynomial.scale(coefficient)
            if not value.terms:
                raise AssertionError("zero expanded good function")
            self.h.append(value)
        self.curves = []
        for x, y in zip(self.x, self.y):
            value = MPoly.constant(self.field, 0)
            for (i, j, k), coefficient in target.quartic.items():
                value += (x**i * y**j).scale(coefficient)
            self.curves.append(value)
        self.omega = (
            self.x[0] * (self.y[1] - self.y[2])
            - self.y[0] * (self.x[1] - self.x[2])
            + self.x[1] * self.y[2]
            - self.y[1] * self.x[2]
        )

    def equations(self, image):
        pivot, normalized = normalize(image)
        out = list(self.curves)
        out.extend(self.h[i] - self.h[pivot].scale(normalized[i]) for i in range(8) if i != pivot)
        out.append(self.t * self.h[pivot] * self.omega - 1)
        if len(out) != 11:
            raise AssertionError("eleven lift equations")
        return pivot, normalized, out


def canonical_digest(polynomials):
    payload = json.dumps([p.encoded_terms() for p in polynomials], sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode()).hexdigest()


def json_digest(value):
    payload = json.dumps(value, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode()).hexdigest()


def field_metadata(field):
    base = getattr(field, "base", None)
    radicand = getattr(field, "r", None)
    if base is not None and radicand is not None and getattr(base, "degree", None) == 3:
        return {
            "format": "fp3-quadratic-tower-v1",
            "prime": hex(base.p),
            "cubic_modulus_low_to_high": [hex(value) for value in base.modulus],
            "quadratic_relation": "u^2=radicand",
            "quadratic_radicand_fp3": radicand.as_json(),
            "element_encoding": {"a": "fp3-low-to-high", "b": "u-times-fp3-low-to-high"},
        }
    if base is not None and hasattr(field, "modulus") and hasattr(base, "r"):
        return {
            "format": "fp-quadratic-cubic-tower-v1",
            "prime": hex(base.base.p),
            "quadratic_relation": "u^2=radicand",
            "quadratic_radicand_fp": base.r.as_json(),
            "cubic_modulus_low_to_high": bridge.encode(field.modulus),
            "element_encoding": "three low-to-high quadratic coefficients, each encoded as {a,b}",
        }
    raise TypeError("unsupported signed-lift degree-six field tower")


def require_exact_root(equations, values, evaluation_field=None):
    if len(values) != MPoly.variables:
        raise ValueError(f"root has {len(values)} values, expected {MPoly.variables}")
    residuals = [
        polynomial.evaluate(values, evaluation_field) for polynomial in equations
    ]
    if any(residuals):
        first = next(index for index, value in enumerate(residuals) if value)
        raise ValueError(f"root fails equation {first}")
    return residuals


def decode_quadratic_root(root, base_field):
    """Decode a signed-root tuple over a declared quadratic extension."""
    metadata = root.get("root_field")
    if not isinstance(metadata, dict) or metadata.get("format") != "quadratic-over-p224-fp6-v1":
        raise ValueError("unsupported signed-root field")
    modulus = metadata.get("modulus_low_to_high")
    if not isinstance(modulus, list) or len(modulus) != 3:
        raise ValueError("signed-root field omits its quadratic modulus")
    q0, q1, q2 = (decode(value, base_field) for value in modulus)
    if q2 != base_field.one:
        raise ValueError("signed-root quadratic modulus is not monic")
    radicand = q1 * q1 / 4 - q0
    if decode(metadata.get("depressed_radicand"), base_field) != radicand:
        raise ValueError("signed-root quadratic field relation mismatch")
    extension = bridge.ft.nist.QuadContext(base_field, radicand)
    values = []
    for value in root.get("values", []):
        if not isinstance(value, dict) or set(value) != {"a", "b"}:
            raise ValueError("invalid quadratic signed-root value")
        values.append(
            extension.e(
                decode(value["a"], base_field),
                decode(value["b"], base_field),
            )
        )
    return extension, values


def lift_target_field(target, extension):
    """Base-change the plane-quartic target to a quadratic extension."""
    return bridge.TargetWeil(
        extension,
        {monomial: extension.e(value) for monomial, value in target.quartic.items()},
        {
            label: tuple(extension.e(value) for value in line)
            for label, line in target.lines.items()
        },
        target.delta,
        (
            tuple(extension.e(value) for value in target.infinity1),
            tuple(extension.e(value) for value in target.infinity2),
        ),
    )


def descend_quadratic_value(value):
    if value.b:
        raise ValueError("quadratic signed divisor does not descend to the coefficient field")
    return value.a


def source_kummer(engine, quotient, theta_null, argument=None):
    """Return the bridged eight-coordinate Kummer image of a source point.

    ``engine.generic`` remains the normalization fixture for the normal Weil
    set, but map evaluation may use any explicit product point.  Keeping the
    argument separate is essential for additive-fixture checks: the evaluator
    consumes source coordinates and never a scalar used to construct a test
    fixture.
    """
    if argument is None:
        argument = engine.generic
    values = engine.quotient_weil_values(argument, quotient)[:8]
    return [
        sum((bridge.sign_pair(a, b) * values[b] for b in range(8)), engine.field.zero) / theta_null[a]
        for a in range(8)
    ]


def replay_bridge_row(row, points, target, even, r2, labels, functions):
    if set(row) != {"support_indices", "row_sha256"}:
        raise ValueError("compact bridge row has an unexpected schema")
    triple = tuple(row["support_indices"])
    if len(triple) != 3 or len(set(triple)) != 3 or any(
        not isinstance(index, int) or index < 0 or index >= len(points)
        for index in triple
    ):
        raise ValueError("compact bridge row has invalid support indices")
    chosen = [points[index] for index in triple]
    divisor = bridge.divisor_from_points(chosen, target)
    kummer = even.coordinates(even.values(divisor))
    good = bridge.good_values(chosen, r2, labels, functions, target.field)
    verbose = {
        "support_indices": list(triple),
        "points": bridge.encode(chosen),
        "divisor": bridge.encode_divisor(divisor),
        "kummer": bridge.encode(kummer),
        "good": bridge.encode(good),
    }
    if bridge.json_digest(verbose) != row["row_sha256"]:
        raise ValueError("compact bridge row digest mismatch")
    return chosen, good


def build_certificate(bridge_path, include_context=False):
    bridge_json = json.loads(bridge_path.read_text())
    curve = bridge_json.get("curve")
    expected_format = {
        "P-224": "nist-p224-destination-weil-bridge-v1",
        "P-256": "nist-p256-destination-weil-bridge-v1",
    }.get(curve)
    if (
        bridge_json.get("format") != expected_format
        or bridge_json.get("fit_rank") != 8
        or bridge_json.get("row_encoding")
        != "support-indices-plus-canonical-row-sha256-v1"
    ):
        raise ValueError("unqualified destination bridge")
    reference = bridge_json.get("canonical_origin_divisor")
    if not reference:
        raise ValueError("bridge omits the canonical reference divisor")
    if curve == "P-224":
        setup, target, labels, functions, r2, hashes = bridge.load_p224()
    else:
        setup, target, labels, functions, r2, hashes = bridge.load_p256()
    system = LiftSystem(target, labels, functions, r2)
    engine = bridge.ft.P224ThetaEngine(setup)
    quotient = engine.quotient_theta_data()
    theta = bridge.normalized_theta_constants(engine, quotient)
    even = bridge.EvenKummer(target, theta)
    row_point_source = bridge_json.get(
        "row_point_source", "bitangent-contact-points-v1"
    )
    if row_point_source == "generic-quartic-points-v1" and curve == "P-224":
        points, generic_sha256 = bridge.load_p224_generic_points(target, hashes)
        hashes = dict(hashes)
        hashes["p224_generic_quartic_points.json"] = generic_sha256
    elif row_point_source == "bitangent-contact-points-v1":
        points = bridge.contact_point_pool(target)
    else:
        raise ValueError("unsupported compact bridge point source")
    if bridge_json.get("input_sha256") != hashes:
        raise ValueError("compact bridge input hashes do not match retained inputs")
    expected_pool = bridge_json.get(
        "fit_point_pool", bridge_json.get("contact_point_pool")
    )
    if len(points) != expected_pool:
        raise ValueError("compact bridge fit-point pool mismatch")
    for row in bridge_json["training"]:
        replay_bridge_row(row, points, target, even, r2, labels, functions)
    checks, rejections = 0, 0
    for row in bridge_json["heldout"]:
        chosen, image = replay_bridge_row(
            row, points, target, even, r2, labels, functions
        )
        values = [coordinate for point in chosen for coordinate in point[:2]] + [target.field.zero]
        omega = system.omega.evaluate(values)
        if not omega:
            raise AssertionError("held-out triple is collinear")
        for polynomial, expected in zip(system.h, image):
            if polynomial.evaluate(values) != expected * omega * omega:
                raise AssertionError("expanded good-function value")
            checks += 1
        pivot, normalized, equations = system.equations(image)
        values[6] = (system.h[pivot].evaluate(values) * omega).inverse()
        for equation in equations:
            if equation.evaluate(values):
                raise AssertionError("known triple does not solve lift system")
            checks += 1
        changed = list(image)
        changed[(pivot + 1) % 8] += target.field.one
        if all(not equation.evaluate(values) for equation in system.equations(changed)[2]):
            raise AssertionError("perturbed image was accepted")
        rejections += 1
    zero = [target.field.zero] * 7
    control = [target.field.one] + [target.field.zero] * 7
    saturation = system.equations(control)[2][-1]
    if saturation.evaluate(zero) != -target.field.one:
        raise AssertionError("zero collinear saturation")
    zero[6] = target.field.one
    if saturation.evaluate(zero) != -target.field.one:
        raise AssertionError("unit-t collinear saturation")
    if (system.h[0] * system.omega).evaluate(zero):
        raise AssertionError("symbolic collinear saturation coefficient")
    theta_null = decode_vector(bridge_json["theta_null"], target.field)
    matrix = [decode_vector(row, target.field) for row in bridge_json["good_from_kummer"]]
    kummer = source_kummer(engine, quotient, theta_null)
    source_image = bridge.apply_bridge(matrix, kummer, target.field)
    source_pivot, source_normalized, source_equations = system.equations(source_image)
    shared = system.h + [system.omega] + system.curves
    result = {
        "format": f"nist-{curve.lower().replace('-', '')}-tian-signed-lift-system-v1",
        "curve": curve,
        "standing": "producer-unverified",
        "bridge_sha256": hashlib.sha256(bridge_path.read_bytes()).hexdigest(),
        "input_sha256": hashes,
        "field": field_metadata(target.field),
        "heldout_triples": len(bridge_json["heldout"]),
        "positive_equation_and_value_checks": checks,
        "perturbed_image_rejections": rejections,
        "saturation_checks": 3,
        "variables": ["x1", "y1", "x2", "y2", "x3", "y3", "t"],
        "equations_per_image": 11,
        "shared_polynomial_sha256": canonical_digest(shared),
        "shared_term_counts": [len(p.terms) for p in shared],
        "source_fixture": {
            "name": "finite-field-theta generic source product",
            "kummer": bridge.encode(kummer),
            "normalized_good_image": bridge.encode(source_normalized),
            "pivot": source_pivot,
            "system_sha256": canonical_digest(source_equations),
            "reference_divisor_sha256": json_digest(reference),
            "orientation": "D-minus-canonical-origin",
            "roots_computed": False,
            "signed_divisor_constructed": False,
        },
        "scope": "qualified eleven-polynomial system and known destination roots; source-image signed root remains open",
    }
    if not include_context:
        return result, source_equations
    return result, source_equations, {
        "bridge_json": bridge_json,
        "setup": setup,
        "target": target,
        "labels": labels,
        "functions": functions,
        "r2": r2,
        "system": system,
        "engine": engine,
        "quotient": quotient,
        "theta_null": theta_null,
        "matrix": matrix,
        "source_kummer": kummer,
        "source_image": source_image,
    }


def verify_source_root(bridge_path, root_path):
    root = json.loads(root_path.read_text())
    result, equations, context = build_certificate(bridge_path, include_context=True)
    curve = result["curve"]
    curve_slug = curve.lower().replace("-", "")
    root_format = root.get("format")
    if root_format not in {
        f"nist-{curve_slug}-tian-signed-root-v1",
        f"nist-{curve_slug}-tian-signed-root-v2",
    }:
        raise ValueError("unsupported signed-root format")
    bridge_sha256 = hashlib.sha256(bridge_path.read_bytes()).hexdigest()
    if root.get("bridge_sha256") != bridge_sha256:
        raise ValueError("signed root is not bound to this bridge")
    system_sha256 = result["source_fixture"]["system_sha256"]
    if root.get("system_sha256") != system_sha256:
        raise ValueError("signed root is not bound to this eleven-polynomial system")
    reference = context["bridge_json"]["canonical_origin_divisor"]
    reference_sha256 = json_digest(reference)
    if root.get("reference_divisor_sha256") != reference_sha256:
        raise ValueError("signed root has the wrong reference divisor")
    if root.get("orientation") != "D-minus-canonical-origin":
        raise ValueError("signed root must declare D-minus-canonical-origin orientation")

    target = context["target"]
    if root_format.endswith("-v2"):
        if curve != "P-224":
            raise ValueError("quadratic signed-root format is currently P-224 only")
        evaluation_field, values = decode_quadratic_root(root, target.field)
        evaluation_target = lift_target_field(target, evaluation_field)
    else:
        evaluation_field, evaluation_target = target.field, target
        values = decode_vector(root.get("values", []), target.field)
    require_exact_root(equations, values, evaluation_field)
    points = [
        (
            values[2 * index],
            values[2 * index + 1],
            evaluation_field.one,
        )
        for index in range(3)
    ]
    if len({point[0] for point in points}) != 3:
        raise ValueError("signed root has colliding x support")
    if not context["system"].omega.evaluate(values, evaluation_field):
        raise ValueError("signed root is collinear")
    evaluation_divisor = bridge.divisor_from_points(points, evaluation_target)
    if evaluation_field is target.field:
        divisor = evaluation_divisor
    else:
        divisor = bridge.Divisor(
            tuple(descend_quadratic_value(value) for value in evaluation_divisor.u),
            tuple(descend_quadratic_value(value) for value in evaluation_divisor.v),
        )
        target.check(divisor, 3)

    theta = bridge.normalized_theta_constants(
        context["engine"], context["quotient"]
    )
    even = bridge.EvenKummer(target, theta)
    destination_kummer = even.coordinates(even.values(divisor))
    if not bridge.projective_equal(destination_kummer, context["source_kummer"]):
        raise ValueError("signed root does not re-encode to the source Kummer image")
    good_in_evaluation_field = bridge.good_values(
        points,
        evaluation_field.e(context["r2"]),
        context["labels"],
        [
            [evaluation_field.e(coefficient) for coefficient in row]
            for row in context["functions"]
        ],
        evaluation_field,
    )
    good = (
        good_in_evaluation_field
        if evaluation_field is target.field
        else [descend_quadratic_value(value) for value in good_in_evaluation_field]
    )
    if not bridge.projective_equal(good, context["source_image"]):
        raise ValueError("signed root does not reproduce the bridged good-function image")

    changed = list(values)
    changed[6] += evaluation_field.one
    try:
        require_exact_root(equations, changed, evaluation_field)
    except ValueError:
        mutation_rejected = True
    else:
        mutation_rejected = False
    if not mutation_rejected:
        raise AssertionError("changed saturation variable was accepted")

    return {
        "format": f"nist-{curve_slug}-tian-signed-root-verification-v1",
        "curve": curve,
        "standing": "producer-unverified",
        "bridge_sha256": bridge_sha256,
        "root_sha256": hashlib.sha256(root_path.read_bytes()).hexdigest(),
        "system_sha256": system_sha256,
        "reference_divisor_sha256": reference_sha256,
        "orientation": root["orientation"],
        "equation_checks": len(equations),
        "curve_incidence_checks": 3,
        "root_field_degree": 12 if evaluation_field is not target.field else 6,
        "divisor_descended_to_coefficient_field": True,
        "distinct_support": True,
        "noncollinear_saturation": True,
        "good_image_reencoded": True,
        "destination_kummer_reencoded": True,
        "changed_t_rejected": mutation_rejected,
        "divisor": bridge.encode_divisor(divisor),
        "signed_orientation_verified": False,
        "scope": (
            "exact effective divisor root and Kummer re-encoding; orientation remains a declaration "
            "until an actual destination group-law/dual backend distinguishes D from -D"
        ),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bridge", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--emit-source-system", type=Path)
    parser.add_argument("--verify-source-root", type=Path)
    args = parser.parse_args()
    if args.verify_source_root:
        if args.emit_source_system:
            parser.error("--emit-source-system cannot be combined with --verify-source-root")
        result = verify_source_root(args.bridge, args.verify_source_root)
        encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
        if args.out:
            args.out.write_text(encoded)
        else:
            print(encoded, end="")
        return
    result, equations = build_certificate(args.bridge)
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.out:
        args.out.write_text(encoded)
    else:
        print(encoded, end="")
    if args.emit_source_system:
        curve_slug = result["curve"].lower().replace("-", "")
        payload = {
            "format": f"nist-{curve_slug}-tian-eleven-polynomial-system-v1",
            "curve": result["curve"],
            "variables": result["variables"],
            "equations": [polynomial.encoded_terms() for polynomial in equations],
            "sha256": result["source_fixture"]["system_sha256"],
            "bridge_sha256": result["bridge_sha256"],
            "root_format": f"nist-{curve_slug}-tian-signed-root-v1",
            "field": result["field"],
            "reference_divisor_sha256": result["source_fixture"]["reference_divisor_sha256"],
            "orientation": result["source_fixture"]["orientation"],
            "standing": "producer-unverified",
        }
        args.emit_source_system.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
