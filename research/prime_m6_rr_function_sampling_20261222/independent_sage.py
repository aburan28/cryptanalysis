"""Independent Sage replay of the exact RR witness count and divisor criterion."""
import json
from itertools import combinations
from pathlib import Path
from sage.all import GF, EllipticCurve, matrix

HERE = Path(__file__).resolve().parent
panel = json.loads((HERE / "PANEL.json").read_text())

def phi(P):
    x, y = P[0], P[1]
    return [1, x, y, x*x, x*y, x*x*x, x*x*y]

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
    g, base = chosen[0], chosen[1:]
    assert len(base) == n and r*g == E(0)
    q = None
    for xx in range(p // 2, p):
        v = F(xx)**3 + F(a)*F(xx) + F(b)
        if not v.is_square():
            continue
        yy = v.sqrt()
        if int(yy) % 2:
            yy = -yy
        q = E(F(xx), yy)
        break
    assert q is not None and q not in base and -q not in base
    sources = set()
    eligible = set()
    excluded = {E(0)} | {-v for v in base}
    assert len(excluded) == n + 1
    eligible_words = 0
    words = wq = 0
    witness = nonwitness = None
    for ids in combinations(range(n), 6):
        s = sum((base[i] for i in ids), E(0))
        sources.add(s)
        if s not in excluded:
            eligible.add(s)
            eligible_words += 1
        words += 1
        if s == q:
            wq += 1
            if witness is None:
                witness = ids
        elif nonwitness is None:
            nonwitness = ids
    assert witness is not None and nonwitness is not None
    vrows = [phi(base[i]) for i in witness] + [phi(-q)]
    nrows = [phi(base[i]) for i in nonwitness] + [phi(-q)]
    assert matrix(F, vrows).right_kernel().dimension() == 1
    assert matrix(F, nrows).right_kernel().dimension() == 0
    out = dict(p=p, r=r, n=n, six_words=words, source_support=len(sources),
               eligible_words=eligible_words, eligible_sources=len(eligible),
               eligible_targets=r-n-1,
               w_q=wq, target_x=int(q[0]), target_y=int(q[1]),
               projective_classes=str(sum(p**k for k in range(6))),
               witness_nullity=1, nonwitness_nullity=0)
    print(json.dumps(out, sort_keys=True))
