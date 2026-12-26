#!/usr/bin/env sage
"""Secondary exact Semaev-degree check; this is not a root solver."""

import json
import time
from pathlib import Path

P = 101
A = 2
B = 3
K = GF(P)
E = EllipticCurve(K, [A, B])
points = [P0 for P0 in E.points() if not P0.is_zero()]
chosen = None
for i in range(len(points)):
    for j in range(i + 1, len(points)):
        for k in range(j + 1, len(points)):
            for l in range(k + 1, len(points)):
                ps = [points[t] for t in (i, j, k, l)]
                target = sum(ps, E(0))
                if not target.is_zero() and len({int(P0[0]) for P0 in ps}) == 4:
                    chosen = (ps, target)
                    break
            if chosen:
                break
        if chosen:
            break
    if chosen:
        break
assert chosen is not None
ps, target = chosen
x_target = int(target[0])
R = PolynomialRing(K, names=("x1", "x2", "x3", "x4", "w", "z"))
x1, x2, x3, x4, w, z = R.gens()


def s3(x, y, v):
    return (x-y)**2*v**2 - 2*((x+y)*(x*y+A)+2*B)*v + (x*y-A)**2-4*B*(x+y)


start = time.perf_counter()
s4 = s3(x1, x2, z).resultant(s3(x3, w, z), z)
s5 = s4.resultant(s3(x4, R(x_target), w), w)
xs = [int(P0[0]) for P0 in ps]
assert s5(*xs, 0, 0) == 0
wrong = list(xs)
while s5(*wrong, 0, 0) == 0:
    wrong[0] = (wrong[0]+1) % P
result = {
    "schema": "prime-m6-small-roots-symbolic/1",
    "p": P,
    "a": A,
    "b": B,
    "factor_db_fid": P,
    "target_x": x_target,
    "true_x": xs,
    "wrong_x": wrong,
    "s4_monomials": len(s4.monomials()),
    "s5_monomials": len(s5.monomials()),
    "s5_degrees": [s5.degree(v) for v in (x1, x2, x3, x4)],
    "true_value": 0,
    "wrong_value": int(s5(*wrong, 0, 0)),
    "wall_s": time.perf_counter()-start,
}
Path(__file__).with_name("symbolic.json").write_text(json.dumps(result, indent=2, sort_keys=True, default=int)+"\n")
print(result["s4_monomials"], result["s5_monomials"], result["s5_degrees"])
