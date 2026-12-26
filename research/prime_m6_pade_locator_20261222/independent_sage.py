"""Independent Sage replay of moment-locator pole counts and full-point hits."""
import json
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from sage.all import GF, EllipticCurve

HERE = Path(__file__).resolve().parent
panel = json.loads((HERE / "PANEL.json").read_text())
for cfg in panel["curves"]:
    p, a, b, r, n = (cfg[k] for k in ("p", "a", "b", "r", "n"))
    Fp = GF(p)
    E = EllipticCurve(Fp, [a, b])
    assert E.cardinality() == r
    chosen = []
    for xx in range(p // 3):
        value = Fp(xx)**3 + Fp(a)*Fp(xx) + Fp(b)
        if not value.is_square():
            continue
        yy = value.sqrt()
        if int(yy) % 2:
            yy = -yy
        chosen.append(E(Fp(xx), yy))
        if len(chosen) == n + 1:
            break
    assert len(chosen) == n + 1
    g, base = chosen[0], chosen[1:]
    assert r*g == E(0)
    target = None
    for xx in range(p // 2, p):
        value = Fp(xx)**3 + Fp(a)*Fp(xx) + Fp(b)
        if not value.is_square():
            continue
        yy = value.sqrt()
        if int(yy) % 2:
            yy = -yy
        target = E(Fp(xx), yy)
        break
    assert target is not None and target not in base
    triples = []
    labels = defaultdict(list)
    weights = Counter()
    infinity = 0
    for ids in combinations(range(n), 3):
        point = sum((base[i] for i in ids), E(0))
        triples.append((point, ids))
        labels[point].append(ids)
        if point == E(0):
            infinity += 1
        else:
            weights[int(point[0])] += 1
    x_hits = wrong_sign = overlap = full = residual_inf = 0
    for point, right in triples:
        residual = target - point
        if residual == E(0):
            residual_inf += 1
            for left in labels[residual]:
                if set(left).isdisjoint(right):
                    full += 1
                else:
                    overlap += 1
            continue
        if int(residual[0]) not in weights:
            continue
        x_hits += 1
        if residual not in labels:
            wrong_sign += 1
            continue
        for left in labels[residual]:
            if not set(left).isdisjoint(right):
                overlap += 1
            else:
                assert sum((base[i] for i in left + right), E(0)) == target
                full += 1
    out = dict(p=p, r=r, n=n, m_triples=len(triples), infinity_triples=infinity,
               d_x_roots=len(weights), max_weight=max(weights.values()),
               target_x=int(target[0]), target_y=int(target[1]), x_hits=x_hits,
               wrong_sign_hits=wrong_sign, overlap_hits=overlap,
               verified_full_hits=full, residual_infinity=residual_inf)
    print(json.dumps(out, sort_keys=True))
