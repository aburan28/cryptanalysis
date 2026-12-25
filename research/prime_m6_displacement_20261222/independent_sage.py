"""Independent Sage replay of the quadratic displacement identity."""
import json
from pathlib import Path
from sage.all import GF, EllipticCurve

HERE = Path(__file__).resolve().parent
panel = json.loads((HERE / "PANEL.json").read_text())
rows = []
for cfg in panel["curves"]:
    p, a, b, r, n = (cfg[k] for k in ("p", "a", "b", "r", "n"))
    F = GF(p)
    E = EllipticCurve(F, [a, b])
    assert E.cardinality() == r
    chosen = []
    for xx in range(p // 3):
        v = F(xx)**3 + F(a)*F(xx) + F(b)
        if not v.is_square():
            continue
        yy = v.sqrt()
        if int(yy) % 2:
            yy = -yy
        chosen.append(E(F(xx), yy))
        if len(chosen) == n + 1:
            break
    assert len(chosen) == n + 1
    g, base = chosen[0], chosen[1:]
    assert r*g == E(0)
    failures = 0
    for i, P in enumerate(base):
        x, y = P[0], P[1]
        for j, Q in enumerate(base):
            u, v = Q[0], Q[1]
            rhs = (x*x + a)*u + x*u*u + a*x + 2*b - 2*y*v
            if i == j:
                failures += int(rhs != 0)
            else:
                assert x != u and P + Q != E(0)
                failures += int((x-u)**2 * (P+Q)[0] != rhs)
    assert failures == 0
    rows.append({"p": p, "r": r, "n": n, "checked_entries": n*n, "failures": failures})
    print(json.dumps(rows[-1], sort_keys=True))
