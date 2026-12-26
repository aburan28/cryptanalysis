#!/usr/bin/env sage -python
"""Independent Sage group-law, polynomial-resultant and rank replay."""
import hashlib
import itertools
import json
from pathlib import Path
from sage.all import EllipticCurve, GF, PolynomialRing, matrix

HERE = Path(__file__).resolve().parent
PANEL = json.loads((HERE / "INPUTS.json").read_text())["panel"]
RESULTS = [json.loads(line) for line in (HERE / "results.jsonl").read_text().splitlines()]


def point_at(curve, p, a, b, x):
    f = curve.base_ring()
    xx = f(x)
    val = xx**3 + f(a)*xx + f(b)
    if not val.is_square():
        return None
    y = int(val.sqrt())
    if y & 1:
        y = p-y
    return curve(xx, f(y))


def coord(point):
    return None if point.is_zero() else (int(point[0]), int(point[1]))


def digest(points):
    payload = json.dumps(sorted([list(coord(pt)) for pt in points]), separators=(",", ":")).encode()
    return hashlib.sha256(payload).hexdigest()


def run(panel, expected):
    p, a, b, r, n = panel
    field = GF(p)
    curve = EllipticCurve(field, [a, b])
    assert int(curve.cardinality()) == r
    assert not curve.is_supersingular()
    found = []
    for x in range(p//3):
        if len(found) == n+1:
            break
        pt = point_at(curve, p, a, b, x)
        if pt is not None:
            found.append(pt)
    base = found[1:]
    q = next(point_at(curve, p, a, b, x) for x in range(p//2, p)
             if point_at(curve, p, a, b, x) is not None)
    assert coord(q) == tuple(expected["q"])
    pair = {base[i]+base[j] for i,j in itertools.combinations(range(n),2)}
    support = {sum((base[j] for j in ids), curve(0))
               for ids in itertools.combinations(range(n),6)} - {curve(0), *base}
    assert len(support) == expected["six_support"]
    assert digest(support) == expected["six_support_sha256"]
    nodes = sorted({int(pt[0]) for pt in pair if not pt.is_zero()})
    roots = sorted({int(pt[0]) for pt in (q-c for c in pair) if not pt.is_zero()})
    assert len(nodes) == expected["pair_x"]
    assert len(roots) == expected["translated_distinct_x"]
    def value(u, v):
        U, V = field(u), field(v)
        t = field(1)
        for z in roots:
            Z = field(z)
            s3 = (U-V)**2*Z**2-2*((U+V)*(U*V+a)+2*b)*Z+(U*V-a)**2-4*b*(U+V)
            t *= s3
        return t
    tab = matrix(field, [[value(u,v) for v in nodes] for u in nodes])
    rank = int(tab.rank())
    assert rank == expected["rank"]
    RX = PolynomialRing(field, "Z")
    Z = RX.gen()
    F = RX.one()
    for z in roots:
        F *= Z-field(z)
    checked = []
    for u,v in [(nodes[0],nodes[0]), (nodes[0],nodes[-1]), (nodes[-1],nodes[0])]:
        U,V=field(u),field(v)
        S3=(U-V)**2*Z**2-2*((U+V)*(U*V+a)+2*b)*Z+(U*V-a)**2-4*b*(U+V)
        resultant=F.resultant(S3)
        assert resultant == value(u,v)
        checked.append(int(resultant))
    return dict(p=p,r=r,n=n,ordinary=True,rank=rank,
                group_support=len(support),support_sha256=digest(support),
                root_count=len(roots),sample_resultants=checked,
                exact_rank_equality=True,exact_resultant_equality=True)


if __name__ == "__main__":
    for panel, expected in zip(PANEL[:2], RESULTS[:2]):
        print(json.dumps(run(panel,expected), sort_keys=True), flush=True)
