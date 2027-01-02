"""Cold coordinate-only six-sum relation solver and matched negation rho.

The caller supplies challenge coordinates without the discrete log. This is a
toy correctness control; the micro screen determines the mechanism decision.
"""

import hashlib
import itertools
import json
import random
import sys
from pathlib import Path

from control_micro import Curve, delta, total, triples


def make_base(E, h, B):
    raw, images, seen = [], [], set()
    x = 0
    while len(images) < B:
        y = E.sqrt(E.rhs(x))
        if y is not None and y != 0:
            P = x, min(y, E.p - y)
            F = E.scale(h, P)
            if F is not None and F not in seen:
                raw.append(P)
                images.append(F)
                seen.add(F)
        x += 1
    return images, x


def find_relation(E, R, table):
    for T, witnesses in table.items():
        U = E.add(R, E.neg(T))
        for ids in table.get(U, ()):
            for js in witnesses:
                if not set(ids).intersection(js):
                    return tuple(sorted(ids + js))
    return None


def rank_insert(rows, coeff, rhs, r):
    v = [x % r for x in coeff] + [rhs % r]
    for pivot, old in rows:
        if v[pivot]:
            factor = v[pivot]
            v = [(a - factor * b) % r for a, b in zip(v, old)]
    piv = next((i for i, z in enumerate(v[:-1]) if z), None)
    if piv is None:
        assert v[-1] == 0
        return False
    inv = pow(v[piv], -1, r)
    v = [(z * inv) % r for z in v]
    rows.append((piv, v))
    rows.sort(key=lambda x: x[0])
    return True


def solve_rows(rows, B, r):
    assert len(rows) == B
    values = [0] * B
    for pivot, v in reversed(rows):
        values[pivot] = (v[-1] - sum(v[j] * values[j] for j in range(pivot + 1, B))) % r
    return values


def ic_solve(row, Q):
    E = Curve(row["p"], row["a"], row["b"])
    G, r, B = (row["gx"], row["gy"]), row["r"], row["B"]
    G = tuple(G)
    assert E.on_curve(G) and E.on_curve(Q)
    assert E.scale(r, G) is None and E.scale(r, Q) is None
    base, scanned = make_base(E, row["h"], B)
    table = triples(E, base)
    setup = E.cost()
    rng = random.Random(int.from_bytes(hashlib.sha256((row["name"] + "-ic-20270102").encode()).digest(), "big"))
    basis, attempts, hits, rank_records = [], 0, 0, []
    while len(basis) < B and attempts < 100000:
        a = rng.randrange(r)
        R = E.scale(a, G)
        attempts += 1
        ids = find_relation(E, R, table)
        if ids is not None:
            hits += 1
            coeff = [int(i in ids) for i in range(B)]
            if rank_insert(basis, coeff, a, r):
                rank_records.append({"a": a, "ids": ids})
    assert len(basis) == B, "factor-base rank not reached"
    values = solve_rows(basis, B, r)
    assert all(E.scale(v, G) == P for v, P in zip(values, base))
    target_attempts = 0
    while target_attempts < 100000:
        a = rng.randrange(r)
        R = E.add(Q, E.scale(a, G))
        target_attempts += 1
        ids = find_relation(E, R, table)
        if ids is not None:
            d = (sum(values[i] for i in ids) - a) % r
            if E.scale(d, G) == Q:
                break
    else:
        raise AssertionError("target descent failed")
    cost = E.cost()
    fr_linear_upper = 4 * hits * B * (B + 1) + 4 * B * B * r.bit_length()
    return {"log": d, "verified": True, "base_x_scanned": scanned,
            "setup_cost": setup, "total_cost": cost, "total_Fp": total(cost),
            "Fr_linear_upper": fr_linear_upper,
            "relation_attempts": attempts, "relation_hits": hits,
            "native_rank": len(basis), "target_attempts": target_attempts,
            "base_points": base, "rank_records": rank_records,
            "target_relation": {"a": a, "ids": ids},
            "triple_records": sum(map(len, table.values()))}


def rho_solve(row, Q):
    E = Curve(row["p"], row["a"], row["b"])
    G, r = (row["gx"], row["gy"]), row["r"]
    G = tuple(G)
    assert E.on_curve(G) and E.on_curve(Q)
    assert E.scale(r, G) is None and E.scale(r, Q) is None
    def canon(P, a, b):
        if P is not None and P[1] > E.p - P[1]:
            return E.neg(P), -a % r, -b % r
        return P, a, b
    for restart in range(100):
        seed = int.from_bytes(hashlib.sha256(f'{row["name"]}-rho-{restart}'.encode()).digest(), "big")
        rng = random.Random(seed)
        increments = []
        for _ in range(16):
            u, v = rng.randrange(r), rng.randrange(r)
            increments.append((E.add(E.scale(u, G), E.scale(v, Q)), u, v))
        a, b = seed % r, (seed // r) % r
        P = E.add(E.scale(a, G), E.scale(b, Q))
        seen = {}
        for steps in range(1, 20 * r + 1):
            key, aa, bb = canon(P, a, b)
            if key in seen:
                old_a, old_b = seen[key]
                den = (bb - old_b) % r
                if den:
                    d = (old_a - aa) * pow(den, -1, r) % r
                    if E.scale(d, G) == Q:
                        cost = E.cost()
                        return {"log": d, "verified": True, "cost": cost,
                                "total_Fp": total(cost), "steps": steps,
                                "restart": restart, "peak_states": len(seen)}
                break
            seen[key] = aa, bb
            j = 0 if P is None else P[0] % len(increments)
            T, u, v = increments[j]
            P = E.add(P, T)
            a, b = (a + u) % r, (b + v) % r
    raise AssertionError("rho restarts exhausted")


def main():
    panel = json.loads(Path(__file__).with_name("CONTROL_PANEL.json").read_text())
    challenges = json.loads(Path(sys.argv[1]).read_text())
    out = []
    for row in panel["curves"]:
        Q = tuple(challenges[row["name"]]["Q"])
        ic = ic_solve(row, Q)
        rho = rho_solve(row, Q)
        assert ic["log"] == rho["log"]
        out.append({"name": row["name"], "Q": Q, "ic": ic, "rho": rho})
        print(json.dumps(out[-1]), flush=True)


if __name__ == "__main__":
    main()
