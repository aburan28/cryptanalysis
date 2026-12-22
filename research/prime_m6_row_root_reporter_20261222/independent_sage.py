#!/usr/bin/env sage -python
"""Sage group-law audit plus one actual row resultant and root factorization."""
import hashlib
import itertools
import json
from pathlib import Path
from sage.all import EllipticCurve, GF, PolynomialRing

HERE = Path(__file__).resolve().parent
PANEL = json.loads((HERE / "INPUTS.json").read_text())["panel"]


def point_at(curve, p, a, b, x):
    field = curve.base_ring()
    xx = field(x)
    value = xx**3 + field(a) * xx + field(b)
    if not value.is_square():
        return None
    y = int(value.sqrt())
    if y & 1:
        y = p - y
    return curve(xx, field(y))


def selected(curve, p, a, b, n):
    found = []
    for x in range(p // 3):
        if len(found) == n + 1:
            break
        point = point_at(curve, p, a, b, x)
        if point is not None:
            found.append(point)
    target = next((point for x in range(p // 2, p)
                   if (point := point_at(curve, p, a, b, x)) is not None), None)
    assert len(found) == n + 1 and target is not None
    return found[0], found[1:], target


def coordinates(point):
    return None if point.is_zero() else (int(point[0]), int(point[1]))


def support_digest(points):
    data = json.dumps(sorted([list(coordinates(point)) for point in points]),
                      separators=(",", ":")).encode()
    return hashlib.sha256(data).hexdigest()


def symbolic_control(curve, p, a_coeff, b_coeff, pair_points, target):
    """One row's actual Res_Z(F_Q,S3), factored over Fp."""
    rows = [point for point in pair_points if not point.is_zero()]
    row = rows[0]
    translated = [target - point for point in pair_points]
    x_values = sorted({int(point[0]) for point in translated if not point.is_zero()})
    RX = PolynomialRing(GF(p), "X")
    X = RX.gen()
    RZ = PolynomialRing(RX, "Z")
    Z = RZ.gen()
    F = RZ.one()
    for value in x_values:
        F *= Z - RX.base_ring()(value)
    u = RX.base_ring()(int(row[0]))
    A = RX.base_ring()(a_coeff)
    B = RX.base_ring()(b_coeff)
    q = (u-X)**2 * Z**2 - 2*((u+X)*(u*X+A)+2*B)*Z + (u*X-A)**2 - 4*B*(u+X)
    resultant = RX(F.resultant(q))
    assert resultant and resultant.degree() >= 0
    factored_roots = {int(root) for root, _multiplicity in resultant.roots()}
    expected = set()
    for z in translated:
        if z.is_zero():
            continue
        for point in (row + z, row - z):
            if not point.is_zero():
                expected.add(int(point[0]))
    assert factored_roots == expected
    return dict(resultant_degree=int(resultant.degree()),
                resultant_coefficient_count=int(resultant.degree()) + 1,
                factor_distinct_rational_roots=len(factored_roots),
                expected_group_roots=len(expected),
                exact_root_equality=True)


def run(panel, expected, first):
    p, a, b, r, n = panel
    curve = EllipticCurve(GF(p), [a, b])
    assert int(curve.cardinality()) == r
    assert not curve.is_supersingular()
    generator, base, target = selected(curve, p, a, b, n)
    assert r * generator == curve(0)
    assert coordinates(target) == tuple(expected["fixed_q"])
    pairs = {}
    for i, j in itertools.combinations(range(n), 2):
        point = base[i] + base[j]
        pairs.setdefault(point, []).append(({i, j}, (i, j)))
    assert len(pairs) == expected["pair_distinct_full"]
    pair_points = list(pairs)
    excluded = {curve(0), *base}
    support = set()
    for ids in itertools.combinations(range(n), 6):
        point = sum((base[j] for j in ids), curve(0))
        if point not in excluded:
            support.add(point)
    assert len(support) == expected["six_support"]
    assert support_digest(support) == expected["six_support_sha256"]
    assert r - 1 - n == expected["p_rel_den"]
    assert (target in support) == expected["fixed_q_hit"]
    translated = [target - point for point in pair_points]
    root_counts = []
    for row in pair_points:
        if row.is_zero():
            continue
        roots = set()
        for z in translated:
            if z.is_zero():
                continue
            for point in (row + z, row - z):
                if not point.is_zero():
                    roots.add(int(point[0]))
        root_counts.append(len(roots))
    assert sum(root_counts) == expected["root_outputs"]
    assert min(root_counts) == expected["row_roots_min"]
    assert max(root_counts) == expected["row_roots_max"]
    out = dict(p=p, r=r, n=n, curve_order=int(curve.cardinality()),
               ordinary=True, pair_full=len(pairs), six_support=len(support),
               six_support_sha256=support_digest(support),
               exact_p_rel_num=len(support), exact_p_rel_den=r - 1 - n,
               fixed_q_hit=(target in support), root_outputs=sum(root_counts),
               row_roots_min=min(root_counts), row_roots_max=max(root_counts))
    if first:
        out["symbolic"] = symbolic_control(curve, p, a, b, pair_points, target)
    print(json.dumps(out, sort_keys=True))


def main():
    rows = [json.loads(line) for line in (HERE / "results.jsonl").read_text().splitlines()]
    assert len(rows) == len(PANEL)
    for index, (panel, row) in enumerate(zip(PANEL, rows)):
        run(panel, row, index == 0)


if __name__ == "__main__":
    main()
