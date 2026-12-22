#!/usr/bin/env sage
"""Independent Sage curve, section, norm and exceptional-root replay."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def row(point, K):
    x, y = K(point[0]), K(point[1])
    return [1, x, x*x, x*x*x, y, x*y, x*x*y]


def section_norm(v, q, pins, a, b, K, x):
    A = sum(K(v[i]) * x**i for i in range(4))
    B = sum(K(v[i+4]) * x**i for i in range(3))
    norm = A*A - (x**3 + K(a)*x + K(b))*B*B
    quotient, rem = norm.quo_rem(x - K(q[0]))
    assert rem == 0
    for P in pins:
        quotient, rem = quotient.quo_rem(x - K(P[0]))
        assert rem == 0
    return A, B, quotient


def audit(d):
    p, r, n = d['p'], d['r'], d['n']
    a, b = {4099: (3368, 1303), 65519: (35217, 65113),
            131071: (35095, 108302), 524287: (45093, 323012)}[p]
    K = GF(p)
    E = EllipticCurve(K, [a, b])
    assert E.cardinality() == r
    assert (p + 1 - r) % p != 0
    selected = []
    for xi in range(p//3):
        rhs = K(xi)**3 + K(a)*K(xi) + K(b)
        if rhs.is_square():
            yi = rhs.sqrt()
            selected.append([xi, min(int(yi), p-int(yi))])
            if len(selected) == n+1:
                break
    base = selected[1:]
    q = next([xi, min(int((K(xi)**3+K(a)*K(xi)+K(b)).sqrt()),
                        p-int((K(xi)**3+K(a)*K(xi)+K(b)).sqrt()))]
             for xi in range(p//2, p)
             if (K(xi)**3+K(a)*K(xi)+K(b)).is_square())
    assert q == d['q'] and base[:4] == d['pins']
    mat = matrix(K, [row([q[0], (-q[1]) % p], K),
                     *[row(P, K) for P in d['pins']]])
    assert mat.rank() == 5 and mat.right_kernel().dimension() == 2
    B = matrix(K, d['basis'])
    assert B.rank() == 2 and mat*B.transpose() == 0
    R = PolynomialRing(K, 'x')
    x = R.gen()
    compared = 0
    for t in d['trials']:
        v = B.row(1) if t['t'] is None else B.row(0) + K(t['t'])*B.row(1)
        A, bb, residual = section_norm(v, q, d['pins'], a, b, K, x)
        assert residual.degree() == t['degree']
        full = []
        for xi, mult in residual.roots():
            if bb(xi):
                yi = -A(xi)/bb(xi)
                assert yi*yi == xi**3 + K(a)*xi + K(b)
                full.append((int(xi), int(yi)))
            elif A(xi) == 0:
                rhs = xi**3 + K(a)*xi + K(b)
                assert rhs.is_square()
                yi = rhs.sqrt()
                full += [(int(xi), int(yi)), (int(xi), int(-yi))]
        assert len(full) == t['recovered']
        assert (len(set(full) & (set(map(tuple, base)) - set(map(tuple, d['pins'])))) >= 2) == t['hit']
        compared += 1
    # Planted correctness control only; never included in the natural hit law.
    P6 = [E(P) for P in base[:6]]
    target = sum(P6, E(0))
    assert not target.is_zero() and int(target[0]) not in [P[0] for P in base[:6]]
    qplant = [int(target[0]), int(target[1])]
    planted_rows = [row([qplant[0], (-qplant[1]) % p], K),
                    *[row(P, K) for P in base[:6]]]
    planted_kernel = matrix(K, planted_rows).right_kernel()
    assert planted_kernel.dimension() == 1
    A, bb, residual = section_norm(planted_kernel.basis()[0], qplant,
                                   base[:4], a, b, K, x)
    assert residual(base[4][0]) == 0 and residual(base[5][0]) == 0
    return dict(p=int(p), trials=int(compared), planted=True,
                degree_drops=int(sum(t['degree'] < 2 for t in d['trials'])))


with (HERE/'sage_audit.jsonl').open('w') as out:
    for line in (HERE/'results.jsonl').read_text().splitlines():
        result = audit(json.loads(line))
        out.write(json.dumps(result, sort_keys=True)+'\n')
        print(result)
