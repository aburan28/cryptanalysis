#!/usr/bin/env python3
"""Export Tian's P-224 lift in symmetric divisor coordinates.

The ordered-point system has a built-in sixfold permutation symmetry.  This
module replaces three affine points by

    U(X) = X^3 - s1*X^2 + s2*X - s3,
    V(X) = v0 + v1*X + v2*X^2,

where the points satisfy ``U(x_i)=0`` and ``y_i=V(x_i)``.  Curve incidence is
the vanishing of the three coefficients of ``F(X,V(X),1) mod U``.  Tian's
symmetric functions are evaluated by trace identities in ``F[X]/U``.  The
saturation uses ``omega^2 = v2^2*disc(U)`` and therefore removes the ordering
without losing the non-collinearity condition.

The resulting standard-basis computation remains producer-side.  Extracted
divisors still have to be split, oriented, and replayed through the retained
signed-root verifier.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
from pathlib import Path


ROOT = Path(__file__).parents[1]
ORDERED_SPEC = importlib.util.spec_from_file_location(
    "p224_signed_root_groebner", ROOT / "src" / "p224_signed_root_groebner.py"
)
ordered = importlib.util.module_from_spec(ORDERED_SPEC)
assert ORDERED_SPEC.loader is not None
sys.modules["p224_signed_root_groebner"] = ordered
ORDERED_SPEC.loader.exec_module(ordered)
lift = ordered.lift


VARIABLES = ("s1", "s2", "s3", "v0", "v1", "v2", "tau")


def poly_add(left, right, field):
    size = max(len(left), len(right))
    zero = lift.MPoly.constant(field, 0)
    return [
        (left[index] if index < len(left) else zero)
        + (right[index] if index < len(right) else zero)
        for index in range(size)
    ]


def poly_mul(left, right, field):
    zero = lift.MPoly.constant(field, 0)
    out = [zero for _ in range(len(left) + len(right) - 1)]
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            out[i + j] = out[i + j] + a * b
    return out


def poly_scale(polynomial, coefficient):
    return [value.scale(coefficient) for value in polynomial]


def poly_shift(polynomial, degree, field):
    return [lift.MPoly.constant(field, 0)] * degree + list(polynomial)


class SymmetricDivisorSystem:
    """Tian's eleven equations after quotienting the S_3 point ordering."""

    def __init__(self, target, labels, functions, r2):
        self.field = target.field
        self.target = target
        self.s1, self.s2, self.s3 = [
            lift.MPoly.variable(self.field, index) for index in range(3)
        ]
        self.v0, self.v1, self.v2 = [
            lift.MPoly.variable(self.field, index) for index in range(3, 6)
        ]
        self.tau = lift.MPoly.variable(self.field, 6)
        one = lift.MPoly.constant(self.field, 1)
        zero = lift.MPoly.constant(self.field, 0)

        y = [self.v0, self.v1, self.v2]
        ell = [self.v0.scale(-r2), one - self.v1.scale(r2), self.v2.scale(-r2)]
        ell_squared = poly_mul(ell, ell, self.field)
        self.point_basis = [
            [one],
            [zero, one],
            [zero, zero, one],
            y,
            poly_mul(y, y, self.field),
            poly_shift(y, 1, self.field),
            poly_shift(ell_squared, 1, self.field),
            poly_mul(y, ell_squared, self.field),
        ]

        self.power_remainders = [
            [one, zero, zero],
            [zero, one, zero],
            [zero, zero, one],
        ]
        for _ in range(3, 19):
            c0, c1, c2 = self.power_remainders[-1]
            self.power_remainders.append(
                [c2 * self.s3, c0 - c2 * self.s2, c1 + c2 * self.s1]
            )
        p0 = lift.MPoly.constant(self.field, 3)
        p1 = self.s1
        p2 = self.s1 * self.s1 - self.s2.scale(2)
        self.power_sums = [
            remainder[0].scale(3) + remainder[1] * p1 + remainder[2] * p2
            for remainder in self.power_remainders
        ]

        traces = [self.trace(polynomial) for polynomial in self.point_basis]
        symmetric = []
        for left, middle, right in labels:
            a, b, c = (
                self.point_basis[left],
                self.point_basis[middle],
                self.point_basis[right],
            )
            ab = poly_mul(a, b, self.field)
            ac = poly_mul(a, c, self.field)
            bc = poly_mul(b, c, self.field)
            abc = poly_mul(ab, c, self.field)
            value = traces[left] * traces[middle] * traces[right]
            value -= self.trace(ab) * traces[right]
            value -= self.trace(ac) * traces[middle]
            value -= self.trace(bc) * traces[left]
            value += self.trace(abc).scale(2)
            symmetric.append(value)

        self.h = []
        for coefficients in functions:
            value = lift.MPoly.constant(self.field, 0)
            for coefficient, polynomial in zip(coefficients, symmetric):
                value += polynomial.scale(coefficient)
            if not value.terms:
                raise AssertionError("zero symmetric good function")
            self.h.append(value)

        curve = [zero]
        for (x_degree, y_degree, _), coefficient in target.quartic.items():
            monomial = poly_shift([one], x_degree, self.field)
            for _ in range(y_degree):
                monomial = poly_mul(monomial, y, self.field)
            curve = poly_add(curve, poly_scale(monomial, coefficient), self.field)
        self.curves = self.reduce_mod_u(curve)

        self.discriminant = (
            self.s1**2 * self.s2**2
            - self.s2**3 * 4
            - self.s1**3 * self.s3 * 4
            - self.s3**2 * 27
            + self.s1 * self.s2 * self.s3 * 18
        )

    def trace(self, polynomial):
        if len(polynomial) > len(self.power_sums):
            raise ValueError("trace degree exceeds the precomputed power sums")
        value = lift.MPoly.constant(self.field, 0)
        for coefficient, power_sum in zip(polynomial, self.power_sums):
            value += coefficient * power_sum
        return value

    def reduce_mod_u(self, polynomial):
        if len(polynomial) > len(self.power_remainders):
            raise ValueError("curve degree exceeds the precomputed remainders")
        out = [lift.MPoly.constant(self.field, 0) for _ in range(3)]
        for coefficient, remainder in zip(polynomial, self.power_remainders):
            for index in range(3):
                out[index] += coefficient * remainder[index]
        return out

    def equations(self, image):
        pivot, normalized = lift.normalize(image)
        out = list(self.curves)
        out.extend(
            self.h[index] - self.h[pivot].scale(normalized[index])
            for index in range(8)
            if index != pivot
        )
        omega_squared = self.v2**2 * self.discriminant
        out.append(self.tau * self.h[pivot] ** 2 * omega_squared - 1)
        if len(out) != 11:
            raise AssertionError("eleven symmetric lift equations")
        return pivot, normalized, out


def interpolate(points, field):
    matrix = [[field.one, point[0], point[0] * point[0]] for point in points]
    return lift.bridge.ft.solve_linear(matrix, [point[1] for point in points])


def divisor_coordinates(points, field):
    x1, x2, x3 = [point[0] for point in points]
    v0, v1, v2 = interpolate(points, field)
    s1 = x1 + x2 + x3
    s2 = x1 * x2 + x1 * x3 + x2 * x3
    s3 = x1 * x2 * x3
    return [s1, s2, s3, v0, v1, v2]


def validate_control(system, target, labels, functions, r2):
    points = lift.bridge.contact_point_pool(target)
    chosen = next(
        [points[i], points[j], points[k]]
        for i in range(len(points))
        for j in range(i + 1, len(points))
        for k in range(j + 1, len(points))
        if len({points[i][0], points[j][0], points[k][0]}) == 3
    )
    image = lift.bridge.good_values(chosen, r2, labels, functions, target.field)
    coordinates = divisor_coordinates(chosen, target.field)
    ordered_values = [coordinate for point in chosen for coordinate in point[:2]]
    original = lift.LiftSystem(target, labels, functions, r2)
    for left, right in zip(original.h, system.h):
        if left.evaluate(ordered_values + [target.field.zero]) != right.evaluate(
            coordinates + [target.field.zero]
        ):
            raise AssertionError("symmetric trace rewrite changed a good function")
    pivot, _, equations = system.equations(image)
    saturation_coefficient = (
        system.h[pivot] ** 2 * system.v2**2 * system.discriminant
    ).evaluate(coordinates + [target.field.zero])
    if not saturation_coefficient:
        raise AssertionError("control divisor is not saturated")
    values = coordinates + [saturation_coefficient.inverse()]
    lift.require_exact_root(equations, values)
    return {
        "support_indices": [points.index(point) for point in chosen],
        "good_function_checks": len(system.h),
        "equation_checks": len(equations),
    }


def load_source_system(bridge_path):
    bridge_json = json.loads(bridge_path.read_text())
    if (
        bridge_json.get("format") != "nist-p224-destination-weil-bridge-v1"
        or bridge_json.get("curve") != "P-224"
        or bridge_json.get("fit_rank") != 8
    ):
        raise ValueError("expected the qualified P-224 destination bridge")
    setup, target, labels, functions, r2, hashes = lift.bridge.load_p224()
    system = SymmetricDivisorSystem(target, labels, functions, r2)
    control = validate_control(system, target, labels, functions, r2)
    engine = lift.bridge.ft.P224ThetaEngine(setup)
    quotient = engine.quotient_theta_data()
    theta_null = lift.decode_vector(bridge_json["theta_null"], target.field)
    matrix = [
        lift.decode_vector(row, target.field)
        for row in bridge_json["good_from_kummer"]
    ]
    source_kummer = lift.source_kummer(engine, quotient, theta_null)
    source_image = lift.bridge.apply_bridge(matrix, source_kummer, target.field)
    pivot, _, equations = system.equations(source_image)
    return target, equations, {
        "input_sha256": hashes,
        "pivot": pivot,
        "system_sha256": lift.canonical_digest(equations),
        "control": control,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bridge", type=Path, required=True)
    parser.add_argument("--qualified-system", type=Path, required=True)
    parser.add_argument("--singular-script", type=Path, required=True)
    parser.add_argument("--metadata-out", type=Path, required=True)
    args = parser.parse_args()

    qualified = json.loads(args.qualified_system.read_text())
    ordered_digest = qualified.get("source_fixture", {}).get("system_sha256")
    if not ordered_digest:
        raise ValueError("qualified ordered-point system omits its digest")
    target, equations, source = load_source_system(args.bridge)
    model = ordered.PrimitiveModel(target.field)
    metadata = {
        "format": "nist-p224-tian-symmetric-divisor-groebner-export-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "bridge_sha256": hashlib.sha256(args.bridge.read_bytes()).hexdigest(),
        "qualified_system_sha256": hashlib.sha256(
            args.qualified_system.read_bytes()
        ).hexdigest(),
        "ordered_system_sha256": ordered_digest,
        "symmetric_system_sha256": source["system_sha256"],
        "input_sha256": source["input_sha256"],
        "source_pivot": source["pivot"],
        "prime": hex(model.prime),
        "primitive_element": "a=z+u",
        "primitive_minpoly_low_to_high": [hex(value) for value in model.minpoly],
        "variables": list(VARIABLES),
        "equation_count": len(equations),
        "equation_term_counts": [len(polynomial.terms) for polynomial in equations],
        "monomial_order": "dp(s1,s2,s3,v0,v1,v2,tau),dp(a)",
        "backend": "Singular std over (ZZ/p)[a]/(minpoly)",
        "control": source["control"],
        "roots_computed": False,
        "signed_divisor_constructed": False,
        "scope": "S3-quotiented exact Groebner export; no root or signed divisor is claimed",
    }
    args.metadata_out.write_text(json.dumps(metadata, indent=2, sort_keys=True) + "\n")
    args.singular_script.write_text(
        ordered.render_singular(equations, model, args.metadata_out, VARIABLES)
    )
    print(json.dumps(metadata, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
