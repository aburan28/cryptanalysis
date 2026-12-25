#!/usr/bin/env python3
"""Exact Khuri--Makdisi arithmetic on the accepted P-224 plane quartic.

This is a small, auditable port of the large-model linear-space operations
used by Sage.  It is specialized to a smooth plane quartic and deliberately
keeps the divisor-to-matrix construction explicit.

The canonical origin is the degree-three divisor retained by the destination
Weil bridge.  If it is represented by ``(u0, v0)``, the conic

    S = Y*Z - homogenize(v0, 2)

contains that divisor.  Its residual intersection with the quartic has degree
five.  Consequently ``D + residual(S)`` is an effective degree-eight
representative of the class ``[D - origin]``.  This gives the large model a
rational base divisor without a black-box Riemann--Roch oracle.

The implementation establishes destination group arithmetic only.  It does
not construct the global source correspondence or its polarized transpose.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
import time
from functools import lru_cache
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "destination_weil_bridge", ROOT / "src" / "destination_weil_bridge.py"
)
bridge = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["destination_weil_bridge"] = bridge
SPEC.loader.exec_module(bridge)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rref(rows, width, field):
    """Return a canonical row-space basis over ``field``."""
    a = [list(row) for row in rows if any(row)]
    rank = 0
    for column in range(width):
        pivot = next((row for row in range(rank, len(a)) if a[row][column]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        inverse = a[rank][column].inverse()
        a[rank] = [value * inverse for value in a[rank]]
        for row in range(len(a)):
            if row == rank or not a[row][column]:
                continue
            scale = a[row][column]
            a[row] = [
                left - scale * right for left, right in zip(a[row], a[rank])
            ]
        rank += 1
        if rank == len(a):
            break
    return a[:rank]


def kernel(rows, width, field):
    """Return a row basis for the right kernel of ``rows``."""
    reduced = rref(rows, width, field)
    pivots = []
    for row in reduced:
        pivots.append(next(index for index, value in enumerate(row) if value))
    pivot_set = set(pivots)
    result = []
    for free in (column for column in range(width) if column not in pivot_set):
        vector = [field.zero] * width
        vector[free] = field.one
        for row, pivot in zip(reduced, pivots):
            vector[pivot] = -row[free]
        result.append(vector)
    return result


def dot(left, right, field):
    return sum((x * y for x, y in zip(left, right)), field.zero)


def matrix_digest(rows):
    payload = json.dumps(bridge.encode(rows), sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode()).hexdigest()


class PlaneQuarticRing:
    """Homogeneous coordinate ring with ``Z^4`` as the reduction monomial."""

    def __init__(self, field, quartic):
        self.field = field
        self.quartic = dict(quartic)
        leading = (0, 0, 4)
        if self.quartic.get(leading) != field.one:
            raise ValueError("accepted quartic is not monic in Z^4")
        self.relation = {
            monomial: -coefficient
            for monomial, coefficient in self.quartic.items()
            if monomial != leading and coefficient
        }

    @lru_cache(maxsize=None)
    def monomials(self, degree):
        return tuple(
            (x, y, degree - x - y)
            for x in range(degree + 1)
            for y in range(degree - x + 1)
            if degree - x - y < 4
        )

    @lru_cache(maxsize=None)
    def reduce_monomial(self, monomial):
        x, y, z = monomial
        if z < 4:
            return {monomial: self.field.one}
        result = {}
        for (a, b, c), coefficient in self.relation.items():
            reduced = self.reduce_monomial((x + a, y + b, z - 4 + c))
            for term, value in reduced.items():
                result[term] = result.get(term, self.field.zero) + coefficient * value
        return {term: value for term, value in result.items() if value}

    def vector(self, polynomial, degree):
        basis = self.monomials(degree)
        positions = {monomial: index for index, monomial in enumerate(basis)}
        result = [self.field.zero] * len(basis)
        for monomial, coefficient in polynomial.items():
            for term, scale in self.reduce_monomial(monomial).items():
                result[positions[term]] += coefficient * scale
        return result

    def multiply(self, left, left_degree, right, right_degree):
        polynomial = {}
        for left_coefficient, left_monomial in zip(
            left, self.monomials(left_degree)
        ):
            if not left_coefficient:
                continue
            for right_coefficient, right_monomial in zip(
                right, self.monomials(right_degree)
            ):
                if not right_coefficient:
                    continue
                monomial = tuple(
                    x + y for x, y in zip(left_monomial, right_monomial)
                )
                polynomial[monomial] = (
                    polynomial.get(monomial, self.field.zero)
                    + left_coefficient * right_coefficient
                )
        return self.vector(polynomial, left_degree + right_degree)


class KhuriMakdisiLarge:
    """Large-model group law for a degree-eight conic base divisor."""

    genus = 3
    base_degree = 8

    def __init__(self, ring, base_space):
        self.ring = ring
        self.field = ring.field
        self.v3 = ring.monomials(6)
        self.v6 = ring.monomials(12)
        if len(self.v3) != 22 or len(self.v6) != 46:
            raise AssertionError("plane-quartic section dimensions")
        self.full = [
            [self.field.one if i == j else self.field.zero for j in range(22)]
            for i in range(22)
        ]
        self.zero = rref(base_space, 22, self.field)
        if len(self.zero) != 14:
            raise ValueError("base divisor does not produce a 14-space")
        dense_basis_products = [
            [
                ring.multiply(self.full[i], 6, self.full[j], 6)
                for j in range(22)
            ]
            for i in range(22)
        ]
        self._basis_products = [
            [
                tuple((index, value) for index, value in enumerate(row) if value)
                for row in block
            ]
            for block in dense_basis_products
        ]
        self._product_space_cache = {}
        self._division_space_cache = {}

    @staticmethod
    def space_key(space):
        return tuple(tuple(row) for row in space)

    def product_vector(self, left, right):
        result = [self.field.zero] * 46
        for i, a in enumerate(left):
            if not a:
                continue
            for j, b in enumerate(right):
                if not b:
                    continue
                scale = a * b
                for index, term in self._basis_products[i][j]:
                    result[index] += scale * term
        return result

    def product_space(self, left, right, expected_dimension=None):
        left_key, right_key = self.space_key(left), self.space_key(right)
        key = (left_key, right_key)
        cached = self._product_space_cache.get(key)
        if cached is None:
            cached = self._product_space_cache.get((right_key, left_key))
        if cached is not None:
            return [list(row) for row in cached]
        rows = [self.product_vector(a, b) for a in left for b in right]
        result = rref(rows, 46, self.field)
        if expected_dimension is not None and len(result) != expected_dimension:
            raise ArithmeticError(
                f"product-space dimension {len(result)} != {expected_dimension}"
            )
        self._product_space_cache[key] = self.space_key(result)
        return result

    def division_space(self, divisor_space, product_space, expected_codimension=None):
        key = (self.space_key(divisor_space), self.space_key(product_space))
        cached = self._division_space_cache.get(key)
        if cached is not None:
            return [list(row) for row in cached]
        perpendicular = kernel(product_space, 46, self.field)
        constraints = []
        for divisor_section in divisor_space:
            products = [
                self.product_vector(basis_section, divisor_section)
                for basis_section in self.full
            ]
            for normal in perpendicular:
                constraints.append(
                    [dot(product, normal, self.field) for product in products]
                )
        result = kernel(constraints, 22, self.field)
        if (
            expected_codimension is not None
            and 22 - len(result) != expected_codimension
        ):
            raise ArithmeticError(
                f"division-space codimension {22 - len(result)} != "
                f"{expected_codimension}"
            )
        result = rref(result, 22, self.field)
        self._division_space_cache[key] = self.space_key(result)
        return result

    def add_divisors(self, left, right):
        product = self.product_space(left, right, 30)
        return self.division_space(self.full, product, 16)

    def flip(self, divisor_space):
        product = self.product_space([divisor_space[0]], self.full, 22)
        return self.division_space(divisor_space, product, 8)

    def addflip(self, left, right):
        return self.flip(self.add_divisors(left, right))

    def negate(self, point):
        return self.addflip(point, self.zero)

    def add(self, left, right):
        return self.negate(self.addflip(left, right))

    def equal(self, left, right):
        product = self.product_space([left[0]], right, 14)
        quotient = self.division_space(left, product)
        return bool(quotient)

    def multiple(self, point, scalar):
        if scalar < 0:
            return self.multiple(self.negate(point), -scalar)
        result = self.zero
        addend = point
        while scalar:
            if scalar & 1:
                result = self.add(result, addend)
            scalar >>= 1
            if scalar:
                addend = self.add(addend, addend)
        return result


def decode_divisor(value, field):
    return bridge.Divisor(
        tuple(bridge.decode_p224(coefficient, field) for coefficient in value["u"]),
        tuple(bridge.decode_p224(coefficient, field) for coefficient in value["v"]),
    )


def divisor_constraints(ring, divisor, degree=6):
    """Linear conditions for sections vanishing on an affine ideal ``(u,y-v)``."""
    u, v = list(divisor.u), list(divisor.v)
    divisor_degree = len(u) - 1
    if not divisor_degree or u[-1] != ring.field.one:
        raise ValueError("divisor u-polynomial must be monic")
    x = [ring.field.zero, ring.field.one]
    columns = []
    for x_power, y_power, _ in ring.monomials(degree):
        value = bridge.pmod(
            bridge.pmul(bridge.ppow(x, x_power), bridge.ppow(v, y_power)), u
        )
        columns.append(value + [ring.field.zero] * (divisor_degree - len(value)))
    return [
        [columns[column][row] for column in range(len(columns))]
        for row in range(divisor_degree)
    ]


def divisor_space(ring, *divisors):
    constraints = []
    for divisor in divisors:
        constraints.extend(divisor_constraints(ring, divisor))
    return rref(kernel(constraints, 22, ring.field), 22, ring.field)


def origin_conic_and_residual(target, origin):
    """Return the conic through ``origin`` and its residual degree-five ideal."""
    field = target.field
    x = [field.zero, field.one]
    restricted = target.curve_value(x, list(origin.v))
    residual_u = bridge.pexact(restricted, list(origin.u))
    residual_u = bridge.pmonic(residual_u)
    if len(residual_u) != 6:
        raise ValueError("origin conic does not have affine residual degree five")
    if len(bridge.pgcd(list(origin.u), residual_u)) != 1:
        raise ValueError("origin and conic residual are not disjoint")
    residual = bridge.Divisor(tuple(residual_u), tuple(bridge.pmod(list(origin.v), residual_u)))
    conic = {
        (0, 1, 1): field.one,
        (0, 0, 2): -origin.v[0],
        (1, 0, 1): -origin.v[1],
        (2, 0, 0): -origin.v[2],
    }
    return conic, residual


def conic_base_space(ring, conic):
    conic_vector = ring.vector(conic, 2)
    degree_four_basis = [
        [
            ring.field.one if i == j else ring.field.zero
            for j in range(len(ring.monomials(4)))
        ]
        for i in range(len(ring.monomials(4)))
    ]
    return rref(
        [ring.multiply(conic_vector, 2, section, 4) for section in degree_four_basis],
        22,
        ring.field,
    )


def build_context(bridge_path, root_verification_path):
    bridge_json = json.loads(bridge_path.read_text())
    root_verification = json.loads(root_verification_path.read_text())
    if (
        bridge_json.get("format") != "nist-p224-destination-weil-bridge-v1"
        or root_verification.get("format")
        != "nist-p224-tian-signed-root-verification-v1"
        or root_verification.get("bridge_sha256") != sha256(bridge_path)
        or not root_verification.get("divisor_descended_to_coefficient_field")
        or not root_verification.get("destination_kummer_reencoded")
    ):
        raise ValueError("unqualified P-224 bridge/root inputs")
    _, target, _, _, _, input_hashes = bridge.load_p224()
    origin = decode_divisor(bridge_json["canonical_origin_divisor"], target.field)
    divisor = decode_divisor(root_verification["divisor"], target.field)
    target.check(origin, 3)
    target.check(divisor, 3)
    ring = PlaneQuarticRing(target.field, target.quartic)
    conic, residual = origin_conic_and_residual(target, origin)
    base_space = conic_base_space(ring, conic)
    point_space = divisor_space(ring, divisor, residual)
    if len(point_space) != 14:
        raise ValueError("lifted divisor does not produce a 14-space")
    return {
        "target": target,
        "ring": ring,
        "origin": origin,
        "divisor": divisor,
        "residual": residual,
        "base_space": base_space,
        "point_space": point_space,
        "input_hashes": input_hashes,
    }


def build_certificate(bridge_path, root_verification_path, progress=None):
    report = progress or (lambda _message: None)
    start = time.perf_counter()
    context = build_context(bridge_path, root_verification_path)
    context_seconds = time.perf_counter() - start
    report(f"context constructed in {context_seconds:.6f}s")
    model_start = time.perf_counter()
    model = KhuriMakdisiLarge(context["ring"], context["base_space"])
    model_seconds = time.perf_counter() - model_start
    report(f"model initialized in {model_seconds:.6f}s")
    point = context["point_space"]
    zero = model.zero
    operation_start = time.perf_counter()
    negative = model.negate(point)
    negate_seconds = time.perf_counter() - operation_start
    report(f"negation completed in {negate_seconds:.6f}s")
    operation_start = time.perf_counter()
    doubled = model.add(point, point)
    double_seconds = time.perf_counter() - operation_start
    report(f"doubling completed in {double_seconds:.6f}s")
    operation_start = time.perf_counter()
    inverse_sum = model.add(point, negative)
    inverse_add_seconds = time.perf_counter() - operation_start
    report(f"inverse addition completed in {inverse_add_seconds:.6f}s")
    operation_start = time.perf_counter()
    identity_image = model.add(zero, point)
    identity_add_seconds = time.perf_counter() - operation_start
    report(f"identity addition completed in {identity_add_seconds:.6f}s")
    checks = {
        "zero_self_equal": model.equal(zero, zero),
        "point_self_equal": model.equal(point, point),
        "point_not_zero": not model.equal(point, zero),
        "negation_distinguishes_generic_point": not model.equal(point, negative),
        "left_identity": model.equal(identity_image, point),
        "inverse_sum": model.equal(inverse_sum, zero),
        "double_has_expected_rank": len(doubled) == 14,
    }
    if not all(checks.values()):
        failed = [name for name, passed in checks.items() if not passed]
        raise AssertionError(f"Khuri--Makdisi checks failed: {failed}")
    report("all class-equality checks passed")
    elapsed = time.perf_counter() - start
    input_sha256 = {
        "p224_destination_weil_bridge.json": sha256(bridge_path),
        "p224_signed_root_verification.json": sha256(root_verification_path),
        **context["input_hashes"],
    }
    return {
        "format": "nist-p224-jacobian-khuri-makdisi-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "input_sha256": input_sha256,
        "model": {
            "algorithm": "Khuri-Makdisi large model",
            "genus": 3,
            "base_divisor_degree": 8,
            "base_divisor": "div(Y*Z-homogenize(v_origin,2))",
            "point_class": "[D3-canonical_origin_D3]",
            "effective_representative": "D3 + residual_degree_5",
            "section_dimensions": {"V3": 22, "V6": 46, "W_D": 14},
        },
        "construction_checks": {
            "origin_degree": len(context["origin"].u) - 1,
            "residual_degree": len(context["residual"].u) - 1,
            "origin_residual_coprime": True,
            "base_space_rank": len(context["base_space"]),
            "point_space_rank": len(point),
        },
        "group_law_checks": checks,
        "matrix_sha256": {
            "zero": matrix_digest(zero),
            "point": matrix_digest(point),
            "negative": matrix_digest(negative),
            "double": matrix_digest(doubled),
            "inverse_sum": matrix_digest(inverse_sum),
        },
        "operation_wall_seconds": {
            "context_construction": context_seconds,
            "model_setup": model_seconds,
            "negate": negate_seconds,
            "double": double_seconds,
            "add_inverse": inverse_add_seconds,
            "add_identity": identity_add_seconds,
        },
        "measured_wall_seconds": elapsed,
        "signed_orientation_verified": False,
        "polarized_dual_composition_verified": False,
        "scope": (
            "exact divisor encoding and destination Jacobian group arithmetic for one "
            "generic P-224 lift; no global source map, exceptional-fiber coverage, "
            "transpose correspondence, pi-dagger*pi=[3], DLP, or speedup"
        ),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--bridge",
        type=Path,
        default=ROOT / "artifacts" / "p224_destination_weil_bridge.json",
    )
    parser.add_argument(
        "--root-verification",
        type=Path,
        default=ROOT / "artifacts" / "p224_signed_root_verification.json",
    )
    parser.add_argument("--out", type=Path)
    parser.add_argument("--progress", action="store_true")
    args = parser.parse_args()
    progress = (lambda message: print(message, flush=True)) if args.progress else None
    result = build_certificate(args.bridge, args.root_verification, progress)
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.out:
        args.out.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
