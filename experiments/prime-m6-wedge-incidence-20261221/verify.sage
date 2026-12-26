"""Independent Sage replay of raw public points and all direct relation rows."""
import itertools
import json
import sys
from collections import defaultdict
from sage.all import GF, EllipticCurve, matrix

raw = json.load(open(sys.argv[1]))
for data in raw["curves"]:
    p, a, b, r, n = (data[k] for k in ("p", "a", "b", "r", "N"))
    K = GF(p)
    E = EllipticCurve(K, [a, b])
    assert E.cardinality() == r and E.is_ordinary()
    base = [E(K(x), K(y)) for x, y in data["base"]]
    targets = [E(K(x), K(y)) for x, y in data["targets"]]
    assert len(set(P[0] for P in base + targets)) == len(base) + len(targets)
    B = [base[j*n:(j+1)*n] for j in range(6)]
    left = defaultdict(list)
    for ix in itertools.product(range(n), repeat=3):
        left[B[0][ix[0]] + B[1][ix[1]] + B[2][ix[2]]].append(ix)
    right = [(ix, B[3][ix[0]] + B[4][ix[1]] + B[5][ix[2]])
             for ix in itertools.product(range(n), repeat=3)]
    actual = []
    for ti, Q in enumerate(targets):
        for ix, R in right:
            for jx in left.get(Q - R, ()):
                actual.append([ti, *jx, *ix])
    assert sorted(actual) == sorted(data["all_hits"])
    assert len(actual) == data["hit_count"]
    for ti, *ix in actual:
        P = [B[j][ix[j]] for j in range(6)]
        Q = targets[ti]
        assert sum(P, E(0)) == Q
        def row(T):
            x, y = T.xy()
            return [K(1), x, y, x*x, x*y, x*x*x, x*x*y]
        assert matrix(K, [row(T) for T in P] + [row(-Q)]).det() == 0
        assert matrix(K, [row(T) for T in P] + [row(Q)]).det() != 0
    print(f"replayed r={r} targets={len(targets)} relations={len(actual)}")
