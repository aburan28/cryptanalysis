#!/usr/bin/env python3
"""Frozen L(7O) norm-cofactor residual-root component screen."""
from __future__ import annotations

import hashlib
import json
import random
from dataclasses import dataclass


@dataclass(frozen=True)
class Point:
    x: int
    y: int


class Field:
    def __init__(self, p: int):
        self.p = p
        self.n = dict(M=0, S=0, A=0, I=0, leg=0, sqrt=0)

    def add(self, x: int, y: int) -> int:
        self.n["A"] += 1
        return (x + y) % self.p

    def sub(self, x: int, y: int) -> int:
        self.n["A"] += 1
        return (x - y) % self.p

    def mul(self, x: int, y: int) -> int:
        self.n["M"] += 1
        return x * y % self.p

    def sq(self, x: int) -> int:
        self.n["S"] += 1
        return x * x % self.p

    def pow(self, x: int, e: int) -> int:
        v = 1
        while e:
            if e & 1:
                v = self.mul(v, x)
            e >>= 1
            if e:
                x = self.sq(x)
        return v

    def inv(self, x: int) -> int:
        assert x % self.p
        self.n["I"] += 1
        return self.pow(x, self.p - 2)

    def snapshot(self) -> dict:
        return self.n.copy()


class Curve:
    def __init__(self, p: int, a: int, b: int, f: Field):
        self.p, self.a, self.b, self.f = p, a, b, f
        self.branches = dict(infinity=0, double=0, inverse=0, ordinary=0)

    def rhs(self, x: int) -> int:
        f = self.f
        return f.add(f.add(f.mul(f.sq(x), x), f.mul(self.a, x)), self.b)

    def roots(self, x: int) -> list[Point]:
        f = self.f
        z = self.rhs(x)
        if z == 0:
            return [Point(x, 0)]
        f.n["leg"] += 1
        if f.pow(z, (self.p - 1) // 2) != 1:
            return []
        assert self.p % 4 == 3
        f.n["sqrt"] += 1
        y = f.pow(z, (self.p + 1) // 4)
        assert f.sq(y) == z
        return [Point(x, y), Point(x, f.sub(0, y))]

    def neg(self, q: Point | None) -> Point | None:
        return None if q is None else Point(q.x, self.f.sub(0, q.y))

    def add(self, q: Point | None, s: Point | None) -> Point | None:
        if q is None or s is None:
            self.branches["infinity"] += 1
            return s if q is None else q
        f = self.f
        if q.x == s.x and f.add(q.y, s.y) == 0:
            self.branches["inverse"] += 1
            return None
        if q.x == s.x:
            self.branches["double"] += 1
            numerator = f.add(f.mul(3, f.sq(q.x)), self.a)
            denominator = f.mul(2, q.y)
        else:
            self.branches["ordinary"] += 1
            numerator = f.sub(s.y, q.y)
            denominator = f.sub(s.x, q.x)
        lam = f.mul(numerator, f.inv(denominator))
        x = f.sub(f.sub(f.sq(lam), q.x), s.x)
        y = f.sub(f.mul(lam, f.sub(q.x, x)), q.y)
        return Point(x, y)


def pick(curve: Curve, start: int, size: int, avoid_x: set[int] | None = None) -> list[Point]:
    out = []
    for x in range(start, curve.p):
        roots = curve.roots(x)
        if roots and (avoid_x is None or x not in avoid_x):
            out.append(min(roots, key=lambda q: q.y))
            if len(out) == size:
                return out
    raise AssertionError("coordinate scan exhausted")


def rr_row(f: Field, q: Point) -> list[int]:
    x2 = f.sq(q.x)
    x3 = f.mul(x2, q.x)
    xy = f.mul(q.x, q.y)
    x2y = f.mul(x2, q.y)
    return [1, q.x, q.y, x2, xy, x3, x2y]


def null_vector(f: Field, rows: list[list[int]]) -> list[int]:
    matrix = [r[:] for r in rows]
    pivots = []
    for col in range(7):
        pivot = next((i for i in range(len(pivots), 6) if matrix[i][col]), None)
        if pivot is None:
            continue
        rank = len(pivots)
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        iv = f.inv(matrix[rank][col])
        for j in range(col, 7):
            matrix[rank][j] = f.mul(matrix[rank][j], iv)
        for i in range(6):
            if i == rank or matrix[i][col] == 0:
                continue
            c = matrix[i][col]
            for j in range(col, 7):
                matrix[i][j] = f.sub(matrix[i][j], f.mul(c, matrix[rank][j]))
        pivots.append(col)
        if len(pivots) == 6:
            break
    if len(pivots) != 6:
        raise ValueError("rank_drop")
    free = next(j for j in range(7) if j not in pivots)
    out = [0] * 7
    out[free] = 1
    for i, col in enumerate(pivots):
        out[col] = f.sub(0, matrix[i][free])
    for row in rows:
        assert sum(x*y for x, y in zip(row, out)) % f.p == 0
    return out


def poly_mul(f: Field, a: list[int], b: list[int]) -> list[int]:
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] = f.add(out[i+j], f.mul(x, y))
    return out


def norm(f: Field, a: int, b: int, c: list[int]) -> list[int]:
    A = [c[0], c[1], c[3], c[5]]
    B = [c[2], c[4], c[6]]
    aa = poly_mul(f, A, A)
    gb = poly_mul(f, [b, a, 0, 1], poly_mul(f, B, B))
    return [f.sub(aa[i] if i < len(aa) else 0, gb[i] if i < len(gb) else 0) for i in range(8)]


def divide_linear(f: Field, coeffs: list[int], root: int) -> list[int]:
    degree = len(coeffs) - 1
    out = [0] * degree
    out[-1] = coeffs[-1]
    for i in range(degree-1, 0, -1):
        out[i-1] = f.add(coeffs[i], f.mul(root, out[i]))
    remainder = f.add(coeffs[0], f.mul(root, out[0]))
    if remainder:
        raise ValueError("nonzero_norm_remainder")
    return out


def eval_poly(f: Field, coeffs: list[int], x: int) -> int:
    v = 0
    for c in reversed(coeffs):
        v = f.add(f.mul(v, x), c)
    return v


def rr_residual(f: Field, a: int, b: int, known: list[Point], rows: list[list[int]]) -> tuple[Point | None, str]:
    if any(point is None for point in known):
        raise ValueError("point_at_infinity")
    if len(set(known)) != 6:
        raise ValueError("duplicate_full_point")
    c = null_vector(f, rows)
    quotient = norm(f, a, b, c)
    for q in known:
        quotient = divide_linear(f, quotient, q.x)
    assert len(quotient) == 2
    if quotient[1] == 0:
        if quotient[0] == 0:
            raise ValueError("zero_norm")
        return None, "infinity_root"
    x = f.mul(f.sub(0, quotient[0]), f.inv(quotient[1]))
    A = [c[0], c[1], c[3], c[5]]
    B = [c[2], c[4], c[6]]
    denominator = eval_poly(f, B, x)
    if denominator == 0:
        raise ValueError("ambiguous_sign")
    y = f.mul(f.sub(0, eval_poly(f, A, x)), f.inv(denominator))
    return Point(x, y), "finite_root"


def direct_residual(curve: Curve, q: Point | None, points: list[Point]) -> Point | None:
    out = q
    for point in points:
        out = curve.add(out, curve.neg(point))
    return out


def sampled_indices(p: int, target_index: int, probe: int, B: int) -> list[int]:
    seed = int.from_bytes(hashlib.sha256(f"rr-residual-v1|{p}|{target_index}|{probe}".encode()).digest(), "big")
    return random.Random(seed).sample(range(B), 5)


def ms(ops: dict) -> int:
    return ops["M"] + ops["S"]


def unit_controls(p: int, a: int, b: int, base: list[Point]) -> dict:
    f = Field(p); ec = Curve(p, a, b, f)
    five = base[:5]
    q = None
    for point in five:
        q = ec.add(q, point)
    direct = direct_residual(ec, q, five)
    assert direct is None
    known = five + [ec.neg(q)]
    rr, label = rr_residual(f, a, b, known, [rr_row(f, x) for x in known])
    assert rr is None and label == "infinity_root"
    q2 = ec.add(q, five[0])
    known2 = five + [ec.neg(q2)]
    try:
        rr2, label2 = rr_residual(f, a, b, known2, [rr_row(f, x) for x in known2])
    except ValueError as exc:
        rr2, label2 = direct_residual(ec, q2, five), str(exc)
    assert rr2 == five[0] and direct_residual(ec, q2, five) == rr2
    try:
        rr_residual(f, a, b, [five[0]] * 5 + [ec.neg(q2)], [rr_row(f, five[0])] * 5 + [rr_row(f, ec.neg(q2))])
    except ValueError as exc:
        assert str(exc) == "duplicate_full_point"
    else:
        raise AssertionError("duplicate was not rejected")
    assert direct_residual(ec, None, five) is not None
    assert ec.add(q2, ec.neg(five[0])) == q
    assert direct_residual(ec, q2, five) != ec.neg(five[0])
    try:
        rr_residual(f, a, b, five + [None], [rr_row(f, x) for x in five])
    except ValueError as exc:
        assert str(exc) == "point_at_infinity"
    else:
        raise AssertionError("infinity input was not rejected")
    inverse_pair = [five[0], ec.neg(five[0])] + five[1:4]
    target = base[5]
    inverse_known = inverse_pair + [ec.neg(target)]
    try:
        recovered, inverse_label = rr_residual(f, a, b, inverse_known, [rr_row(f, x) for x in inverse_known])
    except ValueError as exc:
        recovered, inverse_label = direct_residual(ec, target, inverse_pair), str(exc)
    assert recovered == direct_residual(ec, target, inverse_pair)
    return dict(infinity_root=label, coincident_root=label2, inverse_x= inverse_label,
                duplicate_rejected=True, wrong_sign_rejected=True, infinity_input_rejected=True, branches=ec.branches)


def run_cell(p: int, a: int, b: int, r: int) -> dict:
    census_f = Field(p); census_ec = Curve(p, a, b, census_f)
    assert 1 + sum(len(census_ec.roots(x)) for x in range(p)) == r
    B = 1
    while B**3 < r:
        B += 1
    base_f = Field(p); base_ec = Curve(p, a, b, base_f)
    base = pick(base_ec, 0, B)
    target_f = Field(p); target_ec = Curve(p, a, b, target_f)
    targets = pick(target_ec, (2*p+2)//3, 32, {v.x for v in base})
    first_target_f = Field(p); first_target_ec = Curve(p, a, b, first_target_f)
    assert pick(first_target_ec, (2*p+2)//3, 1, {v.x for v in base}) == targets[:1]
    base_row_f = Field(p); base_rows = [rr_row(base_row_f, point) for point in base]
    target_row_f = Field(p); target_rows = [rr_row(target_row_f, target_ec.neg(point)) for point in targets]
    first_row_f = Field(p); rr_row(first_row_f, target_ec.neg(targets[0]))
    direct_f = Field(p); direct_ec = Curve(p, a, b, direct_f)
    rr_f = Field(p)
    verify_f = Field(p); verify_ec = Curve(p, a, b, verify_f)
    base_index = set(base)
    transcript = hashlib.sha256()
    direct_hits = rr_hits = 0
    exceptions = dict(rank_drop=0, duplicate_full_point=0, ambiguous_sign=0, infinity_root=0, nonzero_norm_remainder=0)
    first_hits = []
    for ti, q in enumerate(targets):
        negative_q = target_ec.neg(q)
        for j in range(256):
            idx = sampled_indices(p, ti, j, B)
            points = [base[k] for k in idx]
            direct = direct_residual(direct_ec, q, points)
            known = points + [negative_q]
            rows = [base_rows[k] for k in idx] + [target_rows[ti]]
            try:
                algebraic, label = rr_residual(rr_f, a, b, known, rows)
            except ValueError as exc:
                label = str(exc)
                exceptions[label] = exceptions.get(label, 0) + 1
                algebraic = direct  # charged direct fallback, including its own field operations below
                rr_ec_fallback = Curve(p, a, b, rr_f)
                assert direct_residual(rr_ec_fallback, q, points) == algebraic
            if label == "infinity_root":
                exceptions[label] += 1
            assert algebraic == direct
            hit = algebraic in base_index
            assert hit == (direct in base_index)
            direct_hits += hit; rr_hits += hit
            if hit:
                check = algebraic
                for point in reversed(points):
                    check = verify_ec.add(check, point)
                assert check == q
                if len(first_hits) < 12:
                    first_hits.append([ti, j, idx, algebraic.x, algebraic.y])
            root = None if algebraic is None else [algebraic.x, algebraic.y]
            transcript.update(json.dumps([ti,j,idx,root,label,int(hit)], separators=(",", ":")).encode()+b"\n")
    unit = unit_controls(p, a, b, base)
    trials = 32*256
    direct_setup = ms(base_f.snapshot()) + ms(first_target_f.snapshot())
    rr_setup = direct_setup + ms(base_row_f.snapshot()) + ms(first_row_f.snapshot())
    direct_proxy = direct_setup + ms(direct_f.snapshot())/trials*r + ms(verify_f.snapshot())/max(direct_hits,1)*B
    rr_proxy = rr_setup + ms(rr_f.snapshot())/trials*r + ms(verify_f.snapshot())/max(rr_hits,1)*B
    return dict(kind="curve",p=p,a=a,b=b,r=r,B=B,targets=32,probes_per_target=256,trials=trials,
                p_rel_exact=B/r,direct_hits=direct_hits,rr_hits=rr_hits,exceptions=exceptions,
                transcript_sha256=transcript.hexdigest(),first_hits=first_hits,unit_controls=unit,
                base_scan_ops=base_f.snapshot(),target_scan_all_ops=target_f.snapshot(),
                first_target_scan_ops=first_target_f.snapshot(),base_row_ops=base_row_f.snapshot(),
                target_row_all_ops=target_row_f.snapshot(),first_target_row_ops=first_row_f.snapshot(),
                direct_query_ops=direct_f.snapshot(),rr_query_ops=rr_f.snapshot(),verification_ops=verify_f.snapshot(),
                direct_branches=direct_ec.branches,verification_branches=verify_ec.branches,
                census_ops=census_f.snapshot(),cold_setup_direct_ms=direct_setup,cold_setup_rr_ms=rr_setup,
                optimistic_B_probe_count=r,optimistic_direct_B_hit_ms=direct_proxy,optimistic_rr_B_hit_ms=rr_proxy,
                base_point_bytes_lower=16*B,precomputed_row_bytes_lower=7*8*(B+1))


if __name__ == "__main__":
    for cell in [(2579,983,1748,2621),(33647,24268,14204,33547),(63211,54713,13500,63647)]:
        print(json.dumps(run_cell(*cell), sort_keys=True), flush=True)
