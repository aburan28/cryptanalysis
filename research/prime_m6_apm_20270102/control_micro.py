"""Minimal counted cofactor-projection six-sum component screen.

The six-subset census is an audit of p_rel, not charged to the candidate.
No DLP solver is implemented here. All reported attack-cost projections are
optimistic lower bounds and do not constitute end-to-end attack measurements.
"""

import itertools
import json
import math
from collections import Counter
from pathlib import Path


class Curve:
    def __init__(self, p, a, b):
        self.p, self.a, self.b = p, a, b
        self.c = Counter()

    def addf(self, a, b):
        self.c["A"] += 1
        return (a + b) % self.p

    def subf(self, a, b):
        self.c["A"] += 1
        return (a - b) % self.p

    def mulf(self, a, b):
        self.c["M"] += 1
        return (a * b) % self.p

    def sqf(self, a):
        self.c["S"] += 1
        return a * a % self.p

    def powf(self, a, e):
        z = 1
        while e:
            if e & 1:
                z = self.mulf(z, a)
            e >>= 1
            if e:
                a = self.sqf(a)
        return z

    def inv(self, a):
        assert a
        self.c["I"] += 1
        return self.powf(a, self.p - 2)

    def sqrt(self, n):
        if n == 0:
            return 0
        self.c["legendre"] += 1
        if self.powf(n, (self.p - 1) // 2) != 1:
            return None
        self.c["sqrt"] += 1
        if self.p % 4 == 3:
            return self.powf(n, (self.p + 1) // 4)
        q, s = self.p - 1, 0
        while q % 2 == 0:
            q //= 2
            s += 1
        z = 2
        while self.powf(z, (self.p - 1) // 2) != self.p - 1:
            z += 1
        c = self.powf(z, q)
        x = self.powf(n, (q + 1) // 2)
        t = self.powf(n, q)
        m = s
        while t != 1:
            i, t2 = 1, self.sqf(t)
            while t2 != 1:
                t2 = self.sqf(t2)
                i += 1
            bb = self.powf(c, 1 << (m - i - 1))
            x = self.mulf(x, bb)
            b2 = self.sqf(bb)
            t = self.mulf(t, b2)
            c, m = b2, i
        return x

    def on_curve(self, P):
        if P is None:
            return True
        x, y = P
        return self.sqf(y) == self.rhs(x)

    def neg(self, P):
        if P is None:
            return None
        self.c["A"] += 1
        return P[0], -P[1] % self.p

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2 and self.addf(y1, y2) == 0:
            return None
        if P == Q:
            num = self.addf(self.mulf(3, self.sqf(x1)), self.a)
            den = self.mulf(2, y1)
        else:
            num = self.subf(y2, y1)
            den = self.subf(x2, x1)
        lam = self.mulf(num, self.inv(den))
        x3 = self.subf(self.subf(self.sqf(lam), x1), x2)
        y3 = self.subf(self.mulf(lam, self.subf(x1, x3)), y1)
        return x3, y3

    def scale(self, k, P):
        R = None
        while k:
            if k & 1:
                R = self.add(R, P)
            k >>= 1
            if k:
                P = self.add(P, P)
        return R

    def rhs(self, x):
        return self.addf(self.addf(self.mulf(self.sqf(x), x), self.mulf(self.a, x)), self.b)

    def cost(self):
        return {k: self.c[k] for k in ("M", "S", "A", "I", "legendre", "sqrt")}


def total(cost):
    return cost["M"] + cost["S"] + cost["A"]


def delta(after, before):
    return {k: after[k] - before[k] for k in after}


def triples(E, base):
    table = {}
    for ids in itertools.combinations(range(len(base)), 3):
        S = E.add(E.add(base[ids[0]], base[ids[1]]), base[ids[2]])
        table.setdefault(S, []).append(ids)
    return table


def support(E, base, r, subgroup):
    points = set()
    counts = Counter()
    for ids in itertools.combinations(range(len(base)), 6):
        R = None
        for j in ids:
            R = E.add(R, base[j])
        # This scalar multiplication is an audit-only membership test.
        if subgroup or E.scale(r, R) is None:
            points.add(R)
            counts[R] += 1
    return len(points), sum(counts.values()), max(counts.values(), default=0)


def one(row):
    E = Curve(row["p"], row["a"], row["b"])
    p, r, h, B = (row[k] for k in ("p", "r", "h", "B"))
    G = (row["gx"], row["gy"])
    assert E.on_curve(G) and E.scale(r, G) is None and p + 1 - h * r != 0
    E.c.clear()
    raw, projected, seen = [], [], set()
    x = 0
    rejected = Counter()
    while len(projected) < B:
        y = E.sqrt(E.rhs(x))
        if y is None or y == 0:
            rejected["nonpoint_or_torsion"] += 1
        else:
            P = (x, min(y, p - y))
            H = E.scale(h, P)
            if H is None or H in seen:
                rejected["zero_or_duplicate_image"] += 1
            else:
                raw.append(P)
                projected.append(H)
                seen.add(H)
        x += 1
    base_cost = E.cost()
    assert all(E.on_curve(P) and E.scale(r, P) is None for P in projected)
    E.c.clear()
    proj_table = triples(E, projected)
    proj_setup = E.cost()
    E.c.clear()
    raw_table = triples(E, raw)
    raw_setup = E.cost()
    out = {"name": row["name"], "r": r, "p": p, "h": h, "B": B,
           "raw_x_scanned": x, "rejected": dict(rejected),
           "base_cost": base_cost}
    for label, base, table, setup, in_subgroup in (
        ("projected", projected, proj_table, proj_setup, True),
        ("raw", raw, raw_table, raw_setup, False),
    ):
        E.c.clear()
        hit_count, witness_count, max_mult = support(E, base, r, in_subgroup)
        E.c.clear()  # census is not a candidate cost
        for T in table:
            # Audit collision keys; key construction was already charged.
            assert E.on_curve(T)
        E.c.clear()  # key audit is not part of one natural-source query
        for S in table:
            # Fixed full-scan trial on natural subgroup point G.
            E.add(G, E.neg(S))
        query = E.cost()
        p_rel = hit_count / r
        setup_all = total(setup) + (total(base_cost) if label == "projected" else 0)
        projection = math.inf if p_rel == 0 else setup_all + total(query) * (B + 1) / p_rel
        out[label] = {"p_rel_exact": p_rel, "support": hit_count,
                      "witnesses": witness_count, "max_multiplicity": max_mult,
                      "triple_records": math.comb(B, 3), "triple_keys": len(table),
                      "table_setup_cost": setup, "trial_cost": query,
                      "optimistic_collection_Fp": projection,
                      "optimistic_collection_over_sqrt_r": projection / math.sqrt(r)}
    return out


def main():
    path = Path(__file__).with_name("PANEL.json")
    panel = json.loads(path.read_text())
    result = {"protocol": "PROTOCOL.md", "panel": path.name,
              "accounting": "Fp M+S+A; inversion exponentiation included once; support census excluded",
              "rows": [one(row) for row in panel["curves"]]}
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
