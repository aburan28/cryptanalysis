#!/usr/bin/env python3
"""Frozen component screen: E(F_p) versus E(Z/p^2 Z) relation sums."""
from __future__ import annotations

import json
import math
import sys
from dataclasses import dataclass


@dataclass(frozen=True)
class Point:
    x: int = 0
    y: int = 0
    kernel: int | None = None  # None: finite; multiple of p: formal parameter at O


O = Point(kernel=0)


class Curve:
    def __init__(self, p: int, a: int, b: int, ring: bool = False):
        self.p, self.n, self.a, self.b = p, p * p if ring else p, a, b
        self.ring = ring
        self.ops = dict(M=0, S=0, A=0, I=0, same=0, inverse=0, infinity=0)

    def addn(self, x: int, y: int) -> int:
        self.ops["A"] += 1
        return (x + y) % self.n

    def subn(self, x: int, y: int) -> int:
        self.ops["A"] += 1
        return (x - y) % self.n

    def mul(self, x: int, y: int) -> int:
        self.ops["M"] += 1
        return x * y % self.n

    def sq(self, x: int) -> int:
        self.ops["S"] += 1
        return x * x % self.n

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
        assert x % self.p != 0
        self.ops["I"] += 1
        return self.pow(x, (self.p * (self.p - 1) - 1) if self.ring else self.p - 2)

    def rhs(self, x: int) -> int:
        return self.addn(self.addn(self.mul(self.sq(x), x), self.mul(self.a, x)), self.b)

    def valid(self, q: Point) -> bool:
        if q.kernel is not None:
            return q.kernel % self.p == 0 if self.ring else q.kernel == 0
        return self.sq(q.y) == self.rhs(q.x)

    def neg(self, q: Point) -> Point:
        return Point(kernel=(-q.kernel) % self.n) if q.kernel is not None else Point(q.x, self.subn(0, q.y))

    def shift(self, q: Point, t: int) -> Point:
        assert self.ring and t % self.p == 0
        if q.kernel is not None:
            return Point(kernel=self.addn(q.kernel, t))
        dx = self.mul(self.mul(2, q.y), t)
        dy = self.mul(self.addn(self.mul(3, self.sq(q.x)), self.a), t)
        return Point(self.addn(q.x, dx), self.addn(q.y, dy))

    def ordinary_add(self, q: Point, s: Point, same: bool) -> Point:
        if same:
            den = self.mul(2, q.y)
            num = self.addn(self.mul(3, self.sq(q.x)), self.a)
        else:
            den = self.subn(s.x, q.x)
            num = self.subn(s.y, q.y)
        lam = self.mul(num, self.inv(den))
        x = self.subn(self.subn(self.sq(lam), q.x), s.x)
        y = self.subn(self.mul(lam, self.subn(q.x, x)), q.y)
        return Point(x, y)

    def add(self, q: Point, s: Point) -> Point:
        if q.kernel is not None or s.kernel is not None:
            self.ops["infinity"] += 1
            if not self.ring:
                return s if q.kernel is not None else q
            if q.kernel is not None:
                return self.shift(s, q.kernel)
            return self.shift(q, s.kernel)
        if q.x % self.p != s.x % self.p:
            return self.ordinary_add(q, s, False)
        if q.y % self.p == s.y % self.p:
            self.ops["same"] += 1
            if not self.ring:
                return self.ordinary_add(q, q, True)
            t = self.mul(self.subn(s.x, q.x), self.inv(self.mul(2, q.y)))
            assert t % self.p == 0
            return self.shift(self.ordinary_add(q, q, True), t)
        assert (q.y + s.y) % self.p == 0
        self.ops["inverse"] += 1
        if not self.ring:
            return O
        t = self.mul(self.subn(s.x, q.x), self.inv(self.subn(0, self.mul(2, q.y))))
        assert t % self.p == 0
        return Point(kernel=t)

    def scalar(self, k: int, q: Point) -> Point:
        acc, v = O, q
        while k:
            if k & 1:
                acc = self.add(acc, v)
            k >>= 1
            if k:
                v = self.add(v, v)
        return acc

    def snap(self) -> dict:
        return self.ops.copy()


def roots(f: Curve, x: int) -> list[Point]:
    z = f.rhs(x)
    if z == 0:
        return [Point(x, 0)]
    if f.pow(z, (f.p - 1) // 2) != 1:
        return []
    assert f.p % 4 == 3
    y = f.pow(z, (f.p + 1) // 4)
    assert f.sq(y) == z
    return [Point(x, y), Point(x, (-y) % f.p)]


def lift(f: Curve, q: Point) -> Point:
    assert f.ring
    if q.kernel is not None:
        return O
    x, y = q.x, q.y
    delta = (f.rhs(x) - f.sq(y)) % f.n
    assert delta % f.p == 0 and y % f.p
    # The inverse is charged in F_p separately by the caller.
    t = (delta // f.p) * pow(2 * y, -1, f.p) % f.p
    out = Point(x, y + f.p * t)
    assert f.valid(out)
    return out


def reduced(q: Point, p: int) -> Point:
    return O if q.kernel is not None else Point(q.x % p, q.y % p)


def choose(f: Curve, start: int, n: int, avoid: set[Point] | None = None) -> list[Point]:
    out = []
    for x in range(start, f.p):
        rr = roots(f, x)
        if rr:
            q = min(rr, key=lambda z: z.y)
            if avoid is None or q not in avoid:
                out.append(q)
                if len(out) == n:
                    return out
    raise AssertionError("insufficient coordinate points")


def profile_query(f: Curve, base: list[Point], targets: list[Point]) -> tuple[int, dict]:
    index = set(base)
    hits = 0
    for q in targets:
        for a in base:
            qa = f.add(q, f.neg(a))
            for b in base:
                residual = f.add(qa, f.neg(b))
                hits += residual in index
    return hits, f.snap()


def run_cell(p: int, a: int, b: int, r: int) -> dict:
    scan = Curve(p, a, b)
    total = 1
    for x in range(p):
        total += len(roots(scan, x))
    assert total == r
    B = math.isqrt(r)
    while B**3 < r:
        B += 1
    while (B - 1)**3 >= r:
        B -= 1
    setup = Curve(p, a, b)
    base = choose(setup, 0, B)
    targets = choose(setup, (2 * p + 2) // 3, 32, set(base))
    assert len(set(base + targets)) == B + 32
    ring_l = Curve(p, a, b, True)
    lb = [lift(ring_l, q) for q in base]
    lq = [lift(ring_l, q) for q in targets]
    lift_setup = ring_l.snap()
    # c is 0 modulo p and 1 modulo r; [c] kills the reduction kernel.
    c = p * pow(p, -1, r)
    ring_t = Curve(p, a, b, True)
    tb = [ring_t.scalar(c, q) for q in lb]
    tq = [ring_t.scalar(c, q) for q in lq]
    torsion_setup = ring_t.snap()
    for old, new in zip(base + targets, tb + tq):
        assert reduced(new, p) == old and ring_t.scalar(r, new) == O
    torsion_verify = ring_t.snap()
    direct = Curve(p, a, b)
    direct_hits, direct_ops = profile_query(direct, base, targets)
    lifted = Curve(p, a, b, True)
    lifted_hits, lifted_ops = profile_query(lifted, lb, lq)
    torsion = Curve(p, a, b, True)
    torsion_hits, torsion_ops = profile_query(torsion, tb, tq)
    assert torsion_hits == direct_hits
    # Diagnostic exact supports and ordered relation tuple comparison.
    sf, sl, st = Curve(p, a, b), Curve(p, a, b, True), Curve(p, a, b, True)
    support_f, support_l, support_t = set(), set(), set()
    target_f, target_l, target_t = set(targets), set(lq), set(tq)
    relation_f, relation_l, relation_t = set(), set(), set()
    for i in range(B):
        for j in range(B):
            pair_f, pair_l, pair_t = sf.add(base[i], base[j]), sl.add(lb[i], lb[j]), st.add(tb[i], tb[j])
            for k in range(B):
                v_f, v_l, v_t = sf.add(pair_f, base[k]), sl.add(pair_l, lb[k]), st.add(pair_t, tb[k])
                support_f.add(v_f); support_l.add(v_l); support_t.add(v_t)
                if v_f in target_f: relation_f.add((i, j, k, v_f))
                if v_l in target_l: relation_l.add((i, j, k, reduced(v_l, p)))
                if v_t in target_t: relation_t.add((i, j, k, reduced(v_t, p)))
    assert relation_f == relation_t and relation_l <= relation_f
    assert len(support_f) == len(support_t)
    assert len(relation_f) == direct_hits and len(relation_l) == lifted_hits
    pair_tests = 32 * B * B
    direct_ms = direct_ops["M"] + direct_ops["S"]
    torsion_ms = torsion_ops["M"] + torsion_ops["S"]
    result = dict(p=p, a=a, b=b, r=r, B=B, target_count=32, pair_tests=pair_tests,
                  point_count=total, support_direct=len(support_f), support_arbitrary=len(support_l),
                  support_torsion=len(support_t), direct_hits=direct_hits, arbitrary_hits=lifted_hits,
                  torsion_hits=torsion_hits, exact_p_rel=B/r, empirical_direct=direct_hits/pair_tests,
                  direct_ops=direct_ops, arbitrary_ops=lifted_ops, torsion_ops=torsion_ops,
                  scan_ops=scan.snap(), base_target_setup_ops=setup.snap(),
                  arbitrary_lift_ops=lift_setup, torsion_setup_ops=torsion_setup,
                  torsion_verify_ops=torsion_verify, support_ops=dict(direct=sf.snap(), arbitrary=sl.snap(), torsion=st.snap()),
                  optimistic_B_probe_count=r, optimistic_direct_B_hit_ms=(setup.ops["M"] + setup.ops["S"]) + direct_ms / pair_tests * r,
                  optimistic_torsion_B_hit_ring_ms=(lift_setup["M"] + lift_setup["S"] + torsion_setup["M"] + torsion_setup["S"]) + torsion_ms / pair_tests * r,
                  base_table_lower_bytes=16 * B, diagnostic_support_lower_bytes=16 * (len(support_f) + len(support_l) + len(support_t)),
                  relation_tuples_direct=[(i,j,k,v.x,v.y) for i,j,k,v in sorted(relation_f, key=lambda z:(z[0],z[1],z[2]))],
                  relation_tuples_arbitrary=[(i,j,k,v.x,v.y) for i,j,k,v in sorted(relation_l, key=lambda z:(z[0],z[1],z[2]))])
    return result


def unit_controls():
    f = Curve(2579, 983, 1748)
    q = choose(f, 0, 1)[0]
    ring = Curve(2579, 983, 1748, True)
    l = lift(ring, q)
    assert ring.add(l, O) == l
    assert ring.add(l, ring.neg(l)) == O
    assert ring.add(l, l) == ring.scalar(2, l)
    assert ring.add(ring.add(l, l), l) == ring.scalar(3, l)
    k = Point(kernel=2579)
    assert ring.add(k, ring.neg(k)) == O
    shifted = ring.add(l, k)
    assert ring.valid(shifted) and reduced(shifted, 2579) == q
    assert ring.add(l, ring.neg(shifted)) == ring.neg(k)
    assert ring.add(shifted, l) == ring.add(ring.add(l, l), k)
    return ring.snap()


if __name__ == "__main__":
    print(json.dumps(dict(kind="units", ops=unit_controls()), sort_keys=True), flush=True)
    for cell in [(2579, 983, 1748, 2621), (33647, 24268, 14204, 33547), (63211, 54713, 13500, 63647)]:
        print(json.dumps(dict(kind="curve", **run_cell(*cell)), sort_keys=True), flush=True)
