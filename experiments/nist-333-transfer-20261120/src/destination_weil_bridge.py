#!/usr/bin/env python3
"""Exact destination level-2 Weil bridge for the retained NIST quotient.

The first admitted target is P-256 because its artifact retains the full
labelled bitangent marking and Hilbert-90 matrix.  P-224 fails closed until
the corresponding marking is retained.  See DESTINATION_WEIL_BRIDGE_PROTOCOL.
All output is producer-unverified.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import itertools
import json
import sys
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "finite_field_theta", ROOT / "src" / "finite_field_theta.py"
)
ft = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["finite_field_theta"] = ft
SPEC.loader.exec_module(ft)


def trim(a):
    a = list(a)
    while a and not a[-1]:
        a.pop()
    return a


def padd(a, b):
    n = max(len(a), len(b))
    if not n:
        return []
    zero = (a or b)[0] * 0
    return trim([(a[i] if i < len(a) else zero) + (b[i] if i < len(b) else zero) for i in range(n)])


def pneg(a):
    return [-x for x in a]


def psub(a, b):
    return padd(a, pneg(b))


def pscale(a, c):
    return trim([c * x for x in a])


def pmul(a, b):
    if not a or not b:
        return []
    zero = a[0] * 0
    out = [zero] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return trim(out)


def ppow(a, n):
    one = a[0] ** 0
    out = [one]
    for _ in range(n):
        out = pmul(out, a)
    return out


def pdivmod(a, b):
    a, b = trim(a), trim(b)
    if not b:
        raise ZeroDivisionError("zero polynomial")
    if not a:
        return [], []
    zero, inverse = b[0] * 0, b[-1].inverse()
    q = [zero] * max(0, len(a) - len(b) + 1)
    while len(a) >= len(b):
        d = len(a) - len(b)
        c = a[-1] * inverse
        q[d] += c
        for i, x in enumerate(b):
            a[d + i] -= c * x
        a = trim(a)
    return trim(q), a


def pmod(a, m):
    return pdivmod(a, m)[1]


def pexact(a, b):
    q, r = pdivmod(a, b)
    if r:
        raise ArithmeticError("inexact polynomial division")
    return q


def pmonic(a):
    a = trim(a)
    if not a:
        raise ZeroDivisionError("zero polynomial is not monic")
    return pscale(a, a[-1].inverse())


def pderivative(a):
    return trim([i * a[i] for i in range(1, len(a))])


def pgcd(a, b):
    a, b = trim(a), trim(b)
    while b:
        a, b = b, pmod(a, b)
    return pmonic(a) if a else []


def pinverse(a, modulus):
    a, modulus = pmod(a, modulus), trim(modulus)
    old_r, r = modulus, a
    old_s, s = [], [modulus[0] ** 0]
    while r:
        q, rem = pdivmod(old_r, r)
        old_r, r = r, rem
        old_s, s = s, psub(old_s, pmul(q, s))
    if len(old_r) != 1:
        raise ZeroDivisionError("polynomial is not a unit")
    return pmod(pscale(old_s, old_r[0].inverse()), modulus)


def peval(a, x):
    out = x * 0
    for c in reversed(a):
        out = out * x + c
    return out


def matrix_rank(rows):
    a = [list(row) for row in rows]
    if not a:
        return 0
    rank = 0
    for col in range(len(a[0])):
        pivot = next((r for r in range(rank, len(a)) if a[r][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        inv = a[rank][col].inverse()
        a[rank] = [x * inv for x in a[rank]]
        for r in range(len(a)):
            if r != rank and a[r][col]:
                scale = a[r][col]
                a[r] = [x - scale * y for x, y in zip(a[r], a[rank])]
        rank += 1
        if rank == len(a):
            break
    return rank


def matrix_kernel(rows, width, field):
    a = [list(row) for row in rows]
    rank, pivots = 0, []
    for col in range(width):
        pivot = next((r for r in range(rank, len(a)) if a[r][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        inv = a[rank][col].inverse()
        a[rank] = [x * inv for x in a[rank]]
        for r in range(len(a)):
            if r != rank and a[r][col]:
                scale = a[r][col]
                a[r] = [x - scale * y for x, y in zip(a[r], a[rank])]
        pivots.append(col)
        rank += 1
    out = []
    for free in (c for c in range(width) if c not in pivots):
        v = [field.zero] * width
        v[free] = field.one
        for row, pivot in enumerate(pivots):
            v[pivot] = -a[row][free]
        out.append(v)
    return out


def determinant3(m):
    return (
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    )


def multiplication_matrix(polynomial, modulus, field):
    degree = len(modulus) - 1
    columns = []
    xpower = [field.one]
    for _ in range(degree):
        value = pmod(pmul(polynomial, xpower), modulus)
        columns.append(value + [field.zero] * (degree - len(value)))
        xpower = pmul(xpower, [field.zero, field.one])
    return [[columns[j][i] for j in range(degree)] for i in range(degree)]


def characteristic_code(bits):
    return ft.P224ThetaEngine.index_from_char(tuple(bits))


def theta_parity(code):
    c = ft.P224ThetaEngine.char_from_index(code)
    return sum(c[i] * c[i + 3] for i in range(3)) & 1


def theta_pair(a, b):
    x, y = ft.P224ThetaEngine.char_from_index(a), ft.P224ThetaEngine.char_from_index(b)
    return sum(x[i] * y[i + 3] for i in range(3)) & 1


def sign_pair(a, b):
    return -1 if (a & b).bit_count() & 1 else 1


def normalized_theta_constants(engine, quotient):
    """Resolve the six formal normalization roots in the theta constants.

    ``quotient["factors"]`` omits the characteristic-dependent square-root
    factors recorded in ``quotient["u"]``.  Products with even characteristic
    exponents can use ``theta_product`` directly, but the destination Kummer
    transform needs individual constants with one coherent root choice.
    """
    roots = ft.quotient_normalization_roots(quotient, engine.field)
    constants = []
    for code in range(64):
        characteristic = engine.char_from_index(code)
        value = quotient["factors"][characteristic] * ft.quotient_normalization_factor(
            characteristic, roots, engine.field
        )
        constants.append(value)
    return constants


def normalize_line(line, field):
    for value in reversed(line):
        if value:
            inverse = value.inverse()
            return tuple(x * inverse for x in line)
    raise ValueError("zero line")


def matrix_multiply(a, b, field):
    return [[sum((a[i][k] * b[k][j] for k in range(len(b))), field.zero) for j in range(len(b[0]))] for i in range(len(a))]


def line_multiply(line, matrix, field):
    return normalize_line(
        tuple(sum((line[i] * matrix[i][j] for i in range(3)), field.zero) for j in range(3)),
        field,
    )


@dataclass(frozen=True)
class Divisor:
    u: tuple
    v: tuple


@dataclass(frozen=True)
class Contact:
    modulus: tuple
    x: tuple
    y: tuple
    xnorm: tuple


class TargetWeil:
    def __init__(self, field, quartic, lines, delta, infinity):
        self.field, self.quartic, self.lines, self.delta = field, quartic, lines, delta
        self.infinity1, self.infinity2 = infinity
        self._contacts = {}

    def curve_value(self, x, y, modulus=None):
        out = []
        for (i, j, k), c in self.quartic.items():
            out = padd(out, pscale(pmul(ppow(x, i), ppow(y, j)), c))
        return pmod(out, modulus) if modulus else trim(out)

    def check(self, d, degree=None):
        u, v = list(d.u), list(d.v)
        if degree is not None and len(u) - 1 != degree:
            raise AssertionError("divisor degree mismatch")
        if not u or u[-1] != self.field.one or len(v) >= len(u):
            raise AssertionError("divisor shape")
        if len(pgcd(u, pderivative(u))) != 1:
            raise AssertionError("divisor support is not squarefree")
        if self.curve_value([self.field.zero, self.field.one], v, u):
            raise AssertionError("divisor is not on the target curve")

    def conic_value(self, q, x, y, modulus=None):
        values = [[self.field.one], x, y, pmul(x, x), pmul(x, y), pmul(y, y)]
        out = []
        for c, value in zip(q, values):
            out = padd(out, pscale(value, c))
        return pmod(out, modulus) if modulus else trim(out)

    def infinity_row(self, point):
        x, y, _ = point
        return [self.field.zero, self.field.zero, self.field.zero, x * x, x * y, y * y]

    def finite_rows(self, d):
        u, v = list(d.u), list(d.v)
        x = [self.field.zero, self.field.one]
        values = [[self.field.one], x, v, pmul(x, x), pmul(x, v), pmul(v, v)]
        return [[pmod(value, u)[i] if i < len(pmod(value, u)) else self.field.zero for value in values] for i in range(len(u) - 1)]

    def contact(self, label):
        if label in self._contacts:
            return self._contacts[label]
        a, b, c = self.lines[label]
        t = [self.field.zero, self.field.one]
        if b:
            x, y = t, [-c / b, -a / b]
            vertical = False
        elif a:
            x, y = [-c / a], t
            vertical = True
        else:
            raise ValueError("line at infinity has no finite contact algebra")
        restriction = self.curve_value(x, y)
        gcd = pgcd(restriction, pderivative(restriction))
        if len(restriction) != 5 or len(gcd) != 3:
            raise ValueError("bitangent contact is outside the finite quadratic chart")
        modulus = pmonic(gcd)
        if pmonic(restriction) != pmul(modulus, modulus):
            raise AssertionError("bitangent restriction is not a square")
        x, y = pmod(x, modulus), pmod(y, modulus)
        if self.curve_value(x, y, modulus):
            raise AssertionError("contact algebra curve equation")
        line_value = padd([c], padd(pscale(x, a), pscale(y, b)))
        if pmod(line_value, modulus):
            raise AssertionError("contact algebra line equation")
        xnorm = ppow([-x[0], self.field.one], 2) if vertical else modulus
        answer = Contact(tuple(modulus), tuple(x), tuple(y), tuple(xnorm))
        self._contacts[label] = answer
        return answer

    def contact_rows(self, contact):
        x, y, u = list(contact.x), list(contact.y), list(contact.modulus)
        values = [[self.field.one], x, y, pmul(x, x), pmul(x, y), pmul(y, y)]
        return [[pmod(value, u)[i] if i < len(pmod(value, u)) else self.field.zero for value in values] for i in range(2)]

    def unique_conic(self, finite=(), contacts=(), infinity=()):
        rows = []
        for d in finite:
            rows.extend(self.finite_rows(d))
        for contact in contacts:
            rows.extend(self.contact_rows(contact))
        rows.extend(self.infinity_row(point) for point in infinity)
        basis = matrix_kernel(rows, 6, self.field)
        if len(basis) != 1:
            raise ArithmeticError("conic conditions are not unique")
        return basis[0]

    def residual(self, q, known, expected_degree):
        if not q[5]:
            raise ZeroDivisionError("conic y-leading coefficient")
        b = [q[2], q[4]]
        c = [q[0], q[1], q[3]]
        by_y = [[] for _ in range(5)]
        for (i, j, k), coefficient in self.quartic.items():
            if len(by_y[j]) <= i:
                by_y[j] += [self.field.zero] * (i + 1 - len(by_y[j]))
            by_y[j][i] += coefficient
        n, ell = [], []
        p0, p1 = [self.field.one], []
        for degree in range(5):
            n = padd(n, pmul(by_y[degree], p0))
            ell = padd(ell, pmul(by_y[degree], p1))
            p0, p1 = pscale(pmul(c, p1), -q[5].inverse()), psub(p0, pscale(pmul(b, p1), q[5].inverse()))
        resultant = padd(pscale(pmul(n, n), q[5]), padd(pscale(pmul(pmul(b, ell), n), -1), pmul(c, pmul(ell, ell))))
        u = pmonic(pexact(resultant, known))
        if len(u) - 1 != expected_degree:
            raise AssertionError("unexpected conic residual degree")
        v = pmod(pscale(pmul(n, pinverse(ell, u)), -1), u)
        d = Divisor(tuple(u), tuple(v))
        self.check(d, expected_degree)
        if self.conic_value(q, [self.field.zero, self.field.one], v, u):
            raise AssertionError("residual conic equation")
        if pmonic(resultant) != pmonic(pmul(known, u)):
            raise AssertionError("full conic intersection factorization")
        return d

    def translate(self, d, label, has_infinity1=False):
        contact = self.contact(label)
        infinity = (self.infinity1,) if has_infinity1 else ()
        first = self.unique_conic((d,), (contact,), infinity)
        r = self.residual(first, pmul(list(d.u), list(contact.xnorm)), 3)
        second = self.unique_conic((r,), (), (self.infinity1, self.infinity2))
        return self.residual(second, list(r.u), 3)

    def weil_basis(self, label):
        contact = self.contact(label)
        rows = self.contact_rows(contact) + [self.infinity_row(self.infinity2)]
        basis = matrix_kernel(rows, 6, self.field)
        if len(basis) != 3:
            raise AssertionError("target Weil Riemann-Roch dimension")
        return basis

    def raw(self, label, d):
        self.check(d, 3)
        a, b, c = self.lines[label]
        x, u, v = [self.field.zero, self.field.one], list(d.u), list(d.v)
        line = padd([c], padd(pscale(x, a), pscale(v, b)))
        norm = determinant3(multiplication_matrix(line, u, self.field))
        if not norm or len(v) < 3 or not v[2]:
            raise ZeroDivisionError("target Weil regular denominator")
        columns = []
        for q in self.weil_basis(label):
            value = pmod(self.conic_value(q, x, v), u)
            columns.append(value + [self.field.zero] * (3 - len(value)))
        determinant = determinant3([[columns[j][i] for j in range(3)] for i in range(3)])
        return determinant * determinant / (v[2] * v[2] * norm)

    def contact_points(self, label):
        contact = self.contact(label)
        u = list(contact.modulus)
        discriminant = u[1] * u[1] - 4 * u[0]
        root = ft.field_sqrt(discriminant, self.field)
        roots = ((-u[1] + root) / 2, (-u[1] - root) / 2)
        out = []
        for t in roots:
            out.append((peval(contact.x, t), peval(contact.y, t), self.field.one))
        return out


class EvenKummer:
    def __init__(self, target, theta):
        self.target, self.theta = target, theta
        self.paths = [self.path(code) for code in range(8)]
        self.origin = None
        self.cache = {}
        self.origin, self.origin_pair = self.make_origin()
        self.scales = []
        for code in range(8):
            raw = self.at_torsion_raw(code, 0)
            if not raw or not theta[code]:
                raise ZeroDivisionError("even origin normalization")
            self.scales.append(theta[code] / raw)
        self.nulls = []
        for a in range(8):
            value = target.field.zero
            for b in range(8):
                value += sign_pair(a, b) * theta[8 * a + b]
            if not value:
                raise ZeroDivisionError("theta-null coordinate chart")
            self.nulls.append(value)
        for a in range(8):
            value = sum((sign_pair(a, b) * theta[b] for b in range(8)), target.field.zero)
            if self.nulls[0] * value != self.nulls[a] * self.nulls[a]:
                raise AssertionError("theta-null signed-sum identity")

    def make_origin(self):
        delta = self.target.delta
        for a in range(1, 64):
            b = a ^ delta
            if a == delta or b == delta or not theta_parity(a) or not theta_parity(b):
                continue
            try:
                contact = self.target.contact(b)
                if contact.x != (self.target.field.zero, self.target.field.one):
                    continue
                d = Divisor(contact.modulus, contact.y)
                candidate = self.target.translate(d, a, True)
                self.origin, self.cache = candidate, {0: candidate}
                for code in range(8):
                    self.even_point(code)
                for s in range(8):
                    for t in range(8):
                        if not self.at_torsion_raw(s, t):
                            raise ZeroDivisionError("zero origin torsion value")
                return candidate, (a, b)
            except (ArithmeticError, AssertionError, ValueError, ZeroDivisionError):
                self.origin, self.cache = None, {}
                continue
        raise RuntimeError("canonical origin construction bound exhausted")

    def single(self, code):
        return theta_parity(code ^ self.target.delta) == 1

    def path(self, code):
        if theta_parity(code):
            raise ValueError("even translation path input")
        if code == 0 or self.single(code):
            return (code, 0)
        for first in range(1, 64):
            if not theta_parity(first) and self.single(first) and self.single(first ^ code):
                return (first, first ^ code)
        raise RuntimeError("two-bitangent path bound")

    def raw_single(self, code, d):
        return self.target.field.one if code == 0 else self.target.raw(code ^ self.target.delta, d)

    def even_point(self, code):
        if code in self.cache:
            return self.cache[code]
        d = self.origin
        # ``paths`` retains the eight basis translations used by the bridge,
        # while torsion normalization can request any even code in 0..63.
        # Build those auxiliary paths deterministically instead of indexing
        # the eight-entry basis table.
        path = self.paths[code] if code < len(self.paths) else self.path(code)
        for step in path:
            if step:
                d = self.target.translate(d, step ^ self.target.delta)
        self.cache[code] = d
        return d

    def at_torsion_raw(self, s, t):
        first, second = self.paths[s]
        e = self.even_point(t)
        if not second:
            return self.raw_single(first, e)
        if not theta_parity(t ^ first):
            return self.raw_single(first, e) * self.raw_single(second, self.even_point(t ^ first))
        if theta_parity(t ^ second):
            raise AssertionError("no regular reverse path")
        sign = -1 if theta_pair(first, second) else 1
        return sign * self.raw_single(second, e) * self.raw_single(first, self.even_point(t ^ second))

    def raw(self, s, d, reverse=False):
        first, second = self.paths[s]
        if not second:
            return self.raw_single(first, d)
        if reverse:
            first, second = second, first
        shifted = self.target.translate(d, first ^ self.target.delta)
        value = self.raw_single(first, d) * self.raw_single(second, shifted)
        return -value if reverse and theta_pair(*self.paths[s]) else value

    def shift(self, s, d):
        for step in self.paths[s]:
            if step:
                d = self.target.translate(d, step ^ self.target.delta)
        return d

    def values(self, d):
        values = [self.scales[s] * self.raw(s, d) for s in range(8)]
        if values[0] != self.target.field.one:
            raise AssertionError("zero-characteristic Weil function")
        return values

    def coordinates(self, values):
        return [
            sum((sign_pair(a, b) * values[b] for b in range(8)), self.target.field.zero) / self.nulls[a]
            for a in range(8)
        ]


def divisor_from_points(points, target):
    field = target.field
    if len({p[0] for p in points}) != 3:
        raise ValueError("distinct x support required")
    u = [field.one]
    for x, _, _ in points:
        u = pmul(u, [-x, field.one])
    v = []
    for i, (x, y, _) in enumerate(points):
        term, denominator = [field.one], field.one
        for j, (xx, _, _) in enumerate(points):
            if i != j:
                term = pmul(term, [-xx, field.one])
                denominator *= x - xx
        v = padd(v, pscale(term, y / denominator))
    d = Divisor(tuple(pmonic(u)), tuple(trim(v)))
    target.check(d, 3)
    return d


def contact_point_pool(target):
    points = []
    for label in sorted(target.lines):
        if label == target.delta:
            continue
        try:
            for point in target.contact_points(label):
                if point not in points:
                    points.append(point)
        except (ArithmeticError, AssertionError, ValueError, ZeroDivisionError):
            continue
    return points


def good_basis(point, r2, field):
    x, y, _ = point
    ell = x - r2 * y
    return [field.one, x, x * x, y, y * y, x * y, x * ell * ell, y * ell * ell]


def symmetric_values(points, r2, labels, field):
    basis = [good_basis(point, r2, field) for point in points]
    out = []
    for label in labels:
        value = field.zero
        for permutation in itertools.permutations(label):
            value += basis[0][permutation[0]] * basis[1][permutation[1]] * basis[2][permutation[2]]
        out.append(value)
    return out


def good_values(points, r2, labels, functions, field):
    omega = determinant3(points)
    if not omega:
        raise ValueError("collinear triple")
    symmetric = symmetric_values(points, r2, labels, field)
    return [
        sum(
            (
                coefficient * symmetric[index]
                for index, coefficient in enumerate(row)
                if coefficient
            ),
            field.zero,
        )
        / (omega * omega)
        for row in functions
    ]


def solve_bridge(kummers, goods):
    return [ft.solve_linear(kummers, [row[j] for row in goods]) for j in range(8)]


def apply_bridge(matrix, coordinates, field):
    return [sum((c * x for c, x in zip(row, coordinates)), field.zero) for row in matrix]


def projective_equal(a, b):
    pivot = next((i for i, x in enumerate(b) if x), None)
    if pivot is None or not a[pivot]:
        return False
    return all(x * b[pivot] == y * a[pivot] for x, y in zip(a, b))


def decode_fp3(value, fp3):
    return fp3.e([int(x, 16) if isinstance(x, str) else int(x) for x in value])


def decode_p224(value, field):
    if not isinstance(value, list) or len(value) != 3:
        raise ValueError("P-224 F_(p^6) value must have three cubic coefficients")
    coefficients = []
    for coefficient in value:
        if set(coefficient) != {"a", "b"}:
            raise ValueError("invalid P-224 quadratic coefficient")
        a = [
            int(x, 16) if isinstance(x, str) else int(x)
            for x in coefficient["a"]
        ]
        b = [
            int(x, 16) if isinstance(x, str) else int(x)
            for x in coefficient["b"]
        ]
        coefficients.append(field.base.e(a, b))
    return field.e(coefficients)


def load_p224_generic_points(target, expected_hashes, artifact_path=None):
    artifact_path = artifact_path or ROOT / "artifacts" / "p224_generic_quartic_points.json"
    artifact = json.loads(artifact_path.read_text())
    if (
        artifact.get("format") != "nist-p224-generic-quartic-points-v1"
        or artifact.get("curve") != "P-224"
        or artifact.get("standing") != "producer-unverified"
        or artifact.get("input_sha256") != expected_hashes
        or artifact.get("point_count") != len(artifact.get("points", []))
        or artifact.get("quartic_incidence_checks") != artifact.get("point_count")
        or artifact.get("point_count", 0) < 16
    ):
        raise ValueError("unqualified P-224 generic-point artifact")
    points = []
    for encoded in artifact["points"]:
        if not isinstance(encoded, list) or len(encoded) != 3:
            raise ValueError("invalid P-224 generic projective point")
        point = tuple(decode_p224(value, target.field) for value in encoded)
        if point[2] != target.field.one or target.curve_value([point[0]], [point[1]]):
            raise ValueError("P-224 generic point fails affine quartic incidence")
        points.append(point)
    if len(set(points)) != len(points):
        raise ValueError("duplicate P-224 generic point")
    return points, hashlib.sha256(artifact_path.read_bytes()).hexdigest()


def load_p224(marking_path=None):
    marking_path = marking_path or ROOT / "artifacts" / "p224_marking_descent_verification.json"
    theta_path = ROOT / "artifacts" / "p224_finite_field_theta.json"
    quartic_path = ROOT / "artifacts" / "p224_descended_quartic.json"
    prereq_path = ROOT / "artifacts" / "p224_jacobian_prerequisites.json"
    symmetric_path = ROOT / "artifacts" / "symmetric_lift_space.json"
    if not marking_path.is_file():
        raise ValueError("P-224 marking verification artifact is unavailable")
    setup = ft.p224_setup()
    field = setup["field"]
    marking = json.loads(marking_path.read_text())
    completion_audit = marking.get("aronhold_completion_audit", {})
    if (
        marking.get("format") != "nist-marking-descent-verification-v1"
        or marking.get("curve") != "P-224"
        or marking.get("line_count") != 28
        or not marking.get("labels_recomputed_from_syzygetic_fingerprints")
        or not marking.get("descended_lines_closed_under_frobenius")
        or marking.get("coordinate_round_trip_checks") != 28
        or completion_audit.get("fixed_anchor_count") != 4
        or not completion_audit.get("supplied_completion_is_enumerated")
        or not marking.get("mutation_controls", {}).get("changed_coordinate_matrix_rejected")
    ):
        raise ValueError("unqualified P-224 marking verification artifact")
    retained_hashes = {
        theta_path.name: hashlib.sha256(theta_path.read_bytes()).hexdigest(),
        quartic_path.name: hashlib.sha256(quartic_path.read_bytes()).hexdigest(),
    }
    if marking.get("input_sha256") != retained_hashes:
        raise ValueError("P-224 marking verification is not bound to the retained quartics")
    quartic_artifact = json.loads(quartic_path.read_text())
    prereq = json.loads(prereq_path.read_text())
    symmetric = json.loads(symmetric_path.read_text())["curves"]["P-224"]
    lines = {}
    for row in marking["descended_lines"]:
        old = tuple(decode_p224(value, field) for value in row["coefficients"])
        new = normalize_line((old[1], old[2], old[0]), field)
        label = characteristic_code(row["characteristic"])
        if label in lines:
            raise ValueError("duplicate P-224 descended characteristic")
        lines[label] = new
    if len(lines) != 28:
        raise ValueError("P-224 marking verification does not contain 28 lines")
    quartic = {}
    for row in quartic_artifact["terms"]:
        i, j, k = row["exponents_xyz"]
        quartic[(j, k, i)] = field.e(int(row["coefficient"]))
    delta = characteristic_code(
        marking["canonical_rational_bitangent"]["characteristic"]
    )
    if lines[delta] != (field.zero, field.zero, field.one):
        raise AssertionError("canonical P-224 bitangent does not rotate to Z=0")
    contacts = [field.e(int(row["projective_xyz"][1])) for row in prereq["points"]]
    infinity = ((contacts[0], field.one, field.zero), (contacts[1], field.one, field.zero))
    labels = [
        tuple(value)
        for value in symmetric["column_labels_zero_based_basis_indices"]
    ]
    functions = []
    for sparse in symmetric["kernel_basis_sparse"]:
        row = [field.zero] * 120
        for term in sparse:
            row[term["column"]] = field.e(int(term["coefficient"], 16))
        functions.append(row)
    paths = (marking_path, theta_path, quartic_path, prereq_path, symmetric_path)
    hashes = {path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in paths}
    return (
        setup,
        TargetWeil(field, quartic, lines, delta, infinity),
        labels,
        functions,
        contacts[1],
        hashes,
    )


def load_p256():
    setup = ft.p256_setup()
    field, fp3 = setup["field"], setup["field"].base
    full_path = ROOT / "artifacts" / "p256_full_bitangents.json"
    prereq_path = ROOT / "artifacts" / "p256_jacobian_prerequisites.json"
    symmetric_path = ROOT / "artifacts" / "symmetric_lift_space.json"
    full = json.loads(full_path.read_text())
    prereq = json.loads(prereq_path.read_text())
    symmetric = json.loads(symmetric_path.read_text())["curves"]["P-256"]
    descent = full["frobenius_descent"]["hilbert_90_descent"]
    matrix = [[field.e(decode_fp3(x, fp3)) for x in row] for row in descent["hilbert_90_matrix"]]
    lines = {}
    for row in full["lines"]:
        old = tuple(field.e(decode_fp3(x, fp3)) for x in row["coefficients"])
        descended = line_multiply(old, matrix, field)
        new = normalize_line((descended[1], descended[2], descended[0]), field)
        lines[characteristic_code(row["characteristic"])] = new
    quartic = {}
    for row in descent["base_field_quartic"]:
        i, j, k = row["exponents_xyz"]
        quartic[(j, k, i)] = field.e(int(row["coefficient"], 16))
    delta = characteristic_code(prereq["frobenius_fixed_characteristic"])
    if lines[delta] != (field.zero, field.zero, field.one):
        raise AssertionError("canonical bitangent marking does not descend to Z=0")
    contacts = [field.e(int(x["projective_xyz"][1], 16)) for x in prereq["points"]]
    infinity = ((contacts[0], field.one, field.zero), (contacts[1], field.one, field.zero))
    labels = [tuple(x) for x in symmetric["column_labels_zero_based_basis_indices"]]
    functions = []
    for sparse in symmetric["kernel_basis_sparse"]:
        row = [field.zero] * 120
        for term in sparse:
            row[term["column"]] = field.e(int(term["coefficient"], 16))
        functions.append(row)
    hashes = {
        path.name: hashlib.sha256(path.read_bytes()).hexdigest()
        for path in (full_path, prereq_path, symmetric_path)
    }
    return setup, TargetWeil(field, quartic, lines, delta, infinity), labels, functions, contacts[1], hashes


def encode(value):
    if isinstance(value, (list, tuple)):
        return [encode(x) for x in value]
    return value.as_json()


def encode_divisor(d):
    return {"u": encode(d.u), "v": encode(d.v)}


def json_digest(value):
    encoded = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(encoded).hexdigest()


def compact_row(row):
    required = {"support_indices", "points", "divisor", "kummer", "good"}
    if set(row) != required:
        raise ValueError("verbose bridge row has an unexpected schema")
    return {
        "support_indices": list(row["support_indices"]),
        "row_sha256": json_digest(row),
    }


def compact_existing_certificate(payload):
    if payload.get("format") not in {
        "nist-p224-destination-weil-bridge-v1",
        "nist-p256-destination-weil-bridge-v1",
    }:
        raise ValueError("unsupported destination bridge certificate")
    if payload.get("row_encoding"):
        raise ValueError("destination bridge certificate is already compact")
    result = dict(payload)
    result["training"] = [compact_row(row) for row in payload.get("training", [])]
    result["heldout"] = [compact_row(row) for row in payload.get("heldout", [])]
    result["row_encoding"] = "support-indices-plus-canonical-row-sha256-v1"
    return result


def build_certificate(curve="P-256", marking_path=None):
    if curve == "P-224":
        setup, target, labels, functions, r2, hashes = load_p224(marking_path)
    elif curve == "P-256":
        setup, target, labels, functions, r2, hashes = load_p256()
    else:
        raise ValueError(f"unsupported curve: {curve}")
    engine = ft.P224ThetaEngine(setup)
    quotient = engine.quotient_theta_data()
    theta = normalized_theta_constants(engine, quotient)
    even = EvenKummer(target, theta)
    torsion_checks = 0
    for s in range(8):
        for t in range(8):
            if even.scales[s] * even.at_torsion_raw(s, t) != theta[s ^ t] / theta[t]:
                raise AssertionError("even torsion normalization")
            torsion_checks += 1
    contact_points = contact_point_pool(target)
    if curve == "P-224":
        points, generic_points_sha256 = load_p224_generic_points(target, hashes)
        hashes = dict(hashes)
        hashes["p224_generic_quartic_points.json"] = generic_points_sha256
        row_point_source = "generic-quartic-points-v1"
    else:
        points = contact_points
        row_point_source = "bitangent-contact-points-v1"
    training = []
    count = len(points)
    for attempt in range(1, 1025):
        triple = (attempt % count, (7 * attempt + 3) % count, (19 * attempt + 11) % count)
        if len(set(triple)) < 3:
            continue
        try:
            chosen = [points[i] for i in triple]
            divisor = divisor_from_points(chosen, target)
            coordinates = even.coordinates(even.values(divisor))
            goods = good_values(chosen, r2, labels, functions, target.field)
        except (ArithmeticError, AssertionError, ValueError, ZeroDivisionError):
            continue
        if matrix_rank([row[2] for row in training] + [coordinates]) > len(training):
            training.append((triple, divisor, coordinates, goods))
        if len(training) == 8:
            break
    if len(training) != 8:
        raise RuntimeError("rank-eight training schedule exhausted")
    matrix = solve_bridge([row[2] for row in training], [row[3] for row in training])
    for _, _, k, h in training:
        if apply_bridge(matrix, k, target.field) != h:
            raise AssertionError("training bridge mismatch")
    heldout = []
    used = {tuple(sorted(row[0])) for row in training}
    for attempt in range(1025, 8193):
        triple = (attempt % count, (7 * attempt + 3) % count, (19 * attempt + 11) % count)
        canonical = tuple(sorted(triple))
        if len(set(triple)) < 3 or canonical in used:
            continue
        try:
            chosen = [points[i] for i in triple]
            divisor = divisor_from_points(chosen, target)
            coordinates = even.coordinates(even.values(divisor))
            goods = good_values(chosen, r2, labels, functions, target.field)
        except (ArithmeticError, AssertionError, ValueError, ZeroDivisionError):
            continue
        if apply_bridge(matrix, coordinates, target.field) != goods:
            raise AssertionError("held-out bridge mismatch")
        heldout.append((triple, divisor, coordinates, goods))
        used.add(canonical)
        if len(heldout) == 16:
            break
    if len(heldout) != 16:
        raise RuntimeError("held-out schedule exhausted")
    changed = [row[:] for row in matrix]
    pivot = next(i for i, x in enumerate(heldout[0][2]) if x)
    changed[0][pivot] += target.field.one
    if apply_bridge(changed, heldout[0][2], target.field) == heldout[0][3]:
        raise AssertionError("changed bridge matrix was accepted")
    generic = training[0][1]
    values = even.values(generic)
    commutators = 0
    for s in range(8):
        if even.paths[s][1]:
            if even.raw(s, generic) != even.raw(s, generic, True):
                raise AssertionError("path-order commutator")
            commutators += 1
        shifted = even.values(even.shift(s, generic))
        for t in range(8):
            if values[s] * shifted[t] != values[s ^ t]:
                raise AssertionError("normal even-subgroup equation")
        expected = [x * sign_pair(i, s) for i, x in enumerate(even.coordinates(values))]
        if not projective_equal(even.coordinates(shifted), expected):
            raise AssertionError("Heisenberg sign action")
    origin_coordinates = even.coordinates(even.values(even.origin))
    if not projective_equal(origin_coordinates, even.nulls):
        raise AssertionError("origin theta-null coordinates")
    def rows_json(rows):
        output = []
        for triple, divisor, kummer, good in rows:
            row = {
                "support_indices": list(triple),
                "points": encode([points[i] for i in triple]),
                "divisor": encode_divisor(divisor),
                "kummer": encode(kummer),
                "good": encode(good),
            }
            output.append(compact_row(row))
        return output
    return {
        "format": f"nist-{curve.lower().replace('-', '')}-destination-weil-bridge-v1",
        "curve": curve,
        "standing": "producer-unverified",
        "input_sha256": hashes,
        "field_degree": 6,
        "canonical_bitangent_characteristic": list(engine.char_from_index(target.delta)),
        "canonical_origin_pair_codes": list(even.origin_pair),
        "canonical_origin_divisor": encode_divisor(even.origin),
        "contact_point_pool": len(contact_points),
        "fit_point_pool": len(points),
        "row_point_source": row_point_source,
        "torsion_value_checks": torsion_checks,
        "path_order_commutator_checks": commutators,
        "normal_group_checks": 64,
        "heisenberg_checks": 8,
        "fit_rank": 8,
        "theta_null": encode(even.nulls),
        "scales": encode(even.scales),
        "paths": [list(x) for x in even.paths],
        "good_from_kummer": encode(matrix),
        "row_encoding": "support-indices-plus-canonical-row-sha256-v1",
        "training": rows_json(training),
        "heldout": rows_json(heldout),
        "mutation_controls": {"changed_matrix_entry_rejected": True},
        "scope": "destination Weil-basis bridge; no source-image root, signed map, dual, DLP, or speedup",
    }


def build_p256_certificate():
    return build_certificate("P-256")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--curve", choices=("P-224", "P-256"), default="P-256")
    parser.add_argument("--marking-verification", type=Path)
    parser.add_argument("--compact-existing", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.compact_existing:
        result = compact_existing_certificate(
            json.loads(args.compact_existing.read_text())
        )
    elif args.curve == "P-224" and args.marking_verification is None:
        parser.error("P-224 requires --marking-verification")
    elif args.curve == "P-256" and args.marking_verification is not None:
        parser.error("--marking-verification is only valid for P-224")
    else:
        result = build_certificate(args.curve, args.marking_verification)
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.out:
        args.out.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
