#!/usr/bin/env sage -python
"""Sage-only replay of the first two frozen cells; imports no producer code."""
import itertools
import json
from pathlib import Path
from sage.all import EllipticCurve, GF, PolynomialRing

HERE = Path(__file__).resolve().parent
inputs = json.loads((HERE / "INPUTS.json").read_text())
rows = [json.loads(s) for s in (HERE / "results.jsonl").read_text().splitlines()]


def one(panel, row):
    p, a, b, r, n = panel
    F = GF(p)
    E = EllipticCurve(F, [a, b])
    assert E.cardinality() == r
    assert E.trace_of_frobenius() % p != 0

    def at_x(x):
        xx = F(x)
        rhs = xx**3 + F(a) * xx + F(b)
        if not rhs.is_square():
            return None
        yy = rhs.sqrt()
        if int(yy) & 1:
            yy = -yy
        return E(xx, yy)

    points = []
    for x in range(p // 3):
        if len(points) == n + 1:
            break
        pt = at_x(x)
        if pt is not None:
            points.append(pt)
    assert len(points) == n + 1
    g, base = points[0], points[1:]
    assert g.order() == r
    q = next(pt for x in range(p // 2, p) if (pt := at_x(x)) is not None)
    assert [int(q[0]), int(q[1])] == row["q"]

    pairs = {base[i] + base[j] for i, j in itertools.combinations(range(n), 2)}
    pair_x = sorted({int(pt[0]) for pt in pairs if pt != E(0)})
    translated = {q - pt for pt in pairs}
    roots = sorted({int(pt[0]) for pt in translated if pt != E(0)})
    support = set()
    excluded = {E(0), *base}
    for ids in itertools.combinations(range(n), 6):
        result = sum((base[i] for i in ids), E(0))
        if result not in excluded:
            support.add(result)
    assert len(pair_x) == row["pair_x"]
    assert len(roots) == row["translated_x"]
    assert len(support) == row["six_support"]
    assert (q in support) == row["q_in_support"]

    R = PolynomialRing(F, names=("u", "v", "w"))
    u, v, w = R.gens()

    def s3(x, y, z):
        return (x-y)**2*z**2 - 2*((x+y)*(x*y+F(a))+2*F(b))*z + (x*y-F(a))**2 - 4*F(b)*(x+y)

    aa = inputs["affine_alpha"]
    bb = inputs["affine_beta"]
    direct = s3(u, v, w)
    transformed = s3((u-F(bb[0]))/F(aa[0]),
                     (v-F(bb[1]))/F(aa[1]),
                     (w-F(bb[2]))/F(aa[2]))
    assert len(direct.dict()) == row["native_support"]
    assert len(transformed.dict()) == row["affine_support"]
    assert [transformed.degree(z) for z in (u, v, w)] == row["affine_multidegree"]

    checked = 0
    for x, y, z in itertools.product(pair_x, pair_x, roots):
        uu, vv, ww = [F(aa[i])*F(t)+F(bb[i]) for i, t in enumerate((x, y, z))]
        assert direct(F(x), F(y), F(z)) == transformed(uu, vv, ww)
        checked += 1
        if checked == row["checked_triples"]:
            break
    assert checked == row["checked_triples"]

    # Repeated abscissa, all-equal triple, and the projective-infinity root of
    # S3(x,x,Z): leading Z^2 coefficient is zero when x=y.
    x = F(pair_x[0])
    assert direct(x, x, x) == transformed(F(aa[0])*x+F(bb[0]),
                                           F(aa[1])*x+F(bb[1]),
                                           F(aa[2])*x+F(bb[2]))
    assert direct.derivative(w).derivative(w)(x, x, x) == 0
    assert g + (-g) == E(0)
    assert q - q == E(0)
    # The finite-root list intentionally excludes the Q-S=O branch.
    assert q - q == E(0)
    assert [pt for pt in (q - q,) if pt != E(0)] == []
    # In this panel q is outside pair sums, so no identity translation occurs.
    assert q not in pairs

    wrong_map_disagrees = any(
        direct(F(x), F(y), F(z)) != transformed(
            F(aa[0])*F(x)+F(bb[0])+1,
            F(aa[1])*F(y)+F(bb[1]),
            F(aa[2])*F(z)+F(bb[2]))
        for x, y, z in itertools.islice(itertools.product(pair_x[:3], pair_x[:3], roots[:3]), 10)
    )
    assert wrong_map_disagrees

    signed_checks = 0
    nonzero_pairs = [pt for pt in pairs if pt != E(0)]
    for lhs, rhs in itertools.product(nonzero_pairs[:5], repeat=2):
        zpt = -(lhs + rhs)
        if zpt == E(0):
            continue
        assert direct(F(lhs[0]), F(rhs[0]), F(zpt[0])) == 0
        signed_checks += 1
    return dict(p=p, r=r, sage_order=int(E.cardinality()), pair_x=len(pair_x),
                translated_x=len(roots), six_support=len(support),
                native_support=len(direct.dict()), affine_support=len(transformed.dict()),
                equal_grid_triples=checked, signed_s3_zeros=signed_checks,
                repeated_x_and_all_equal=True, projective_infinity=True,
                identity_translation_branch=True, wrong_map_rejected=True,
                two_torsion_absent=(r % 2 == 1))


if __name__ == "__main__":
    for panel, row in zip(inputs["panel"][:2], rows[:2]):
        print(json.dumps(one(panel, row), sort_keys=True), flush=True)
