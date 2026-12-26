"""Independent Sage replay of representative ring words and exceptional sums."""
import json
from sage.all import EllipticCurve, GF, Zmod

PANEL = json.load(open('research/prime_m6_padic_section_20261222/PANEL.json'))
REGULAR = {
    4099: [0, 1, 5, 14, 16, 17],
    65519: [1, 8, 12, 19, 20, 22],
    131071: [0, 1, 9, 23, 24, 27],
    524287: [5, 9, 12, 15, 23, 26],
}
CENSORED = {
    4099: [0, 1, 3, 5, 13, 16],
    65519: [0, 2, 10, 12, 15, 16],
    131071: [0, 2, 6, 10, 21, 22],
    524287: [3, 5, 6, 17, 18, 20],
}

def canonical_lift(P, E, p, a, b):
    if P.is_zero():
        return E(0)
    x, y = int(P[0]), int(P[1])
    assert y != 0
    modulus = p * p
    f = (x**3 + a*x + b) % modulus
    delta = ((f - y*y) % modulus) // p
    t = (delta * pow(2*y, -1, p)) % p
    return E(Zmod(modulus)(x), Zmod(modulus)(y + p*t))

def main():
    for row in PANEL['curves']:
        p, a, b, r, n = (row[k] for k in ('p','a','b','r','n'))
        F = EllipticCurve(GF(p), [a, b])
        E = EllipticCurve(Zmod(p*p), [a, b])
        assert F.cardinality() == r
        base = []
        for x in range(p//3):
            pts = F.lift_x(GF(p)(x), all=True)
            if pts:
                ys = [int(Q[1]) for Q in pts]
                y = next(y for y in ys if y % 2 == 0)
                base.append(F(GF(p)(x), GF(p)(y)))
            if len(base) == n+1:
                break
        assert len(base) == n+1
        base = base[1:]
        lifted = [canonical_lift(Q, E, p, a, b) for Q in base]
        for label, ids in [('regular', REGULAR[p]), ('censored', CENSORED[p])]:
            projected = sum((base[i] for i in ids), F(0))
            actual = sum((lifted[i] for i in ids), E(0))
            target = canonical_lift(projected, E, p, a, b)
            assert F(GF(p)(actual[0]), GF(p)(actual[1])) == projected
            matches = actual == target
            if label == 'regular':
                assert matches
            print(json.dumps({'p':p,'kind':label,'ids':ids,'matches':bool(matches),
                              'source_x':int(projected[0]),'source_y':int(projected[1])}))
        # The unique prime-to-p torsion section is the homomorphic control.
        k = p * pow(p, -1, r)
        torsion = lambda Q: k * canonical_lift(Q, E, p, a, b)
        U, V = base[0], base[1]
        assert r * torsion(U) == E(0)
        assert torsion(U) + torsion(V) == torsion(U + V)
        assert torsion(U) + (-torsion(U)) == E(0)
        print(json.dumps({'p':p,'kind':'torsion_control','homomorphic':True,'scalar':k}))
        P = lifted[0]
        assert P + (-P) == E(0)
        assert P + E(0) == P
        assert P + P == 2*P

if __name__ == '__main__':
    main()
