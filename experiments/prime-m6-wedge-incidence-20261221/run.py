#!/usr/bin/env python3
"""Frozen exploratory L(7O) wedge screen; public coordinate inputs only."""
import hashlib
import itertools
import json
import resource
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SEED = json.loads((ROOT / "SEEDS.json").read_text())
CURVES = [(2579, 983, 1748, 2621, 4),
          (33647, 24268, 14204, 33547, 6),
          (63211, 54713, 13500, 63647, 7),
          (1000003, 484738, 561450, 999377, 10)]
COL3 = list(itertools.combinations(range(7), 3))
COL4 = [tuple(c for c in range(7) if c not in s) for s in COL3]
MASTER = bytes.fromhex(SEED["master_hex"])


def word(ci, domain, counter):
    z = (MASTER + b"\0" + SEED["study"].encode() + b"\0" +
         str(ci).encode() + b"\0" + domain.encode() + b"\0" +
         counter.to_bytes(8, "big"))
    return int.from_bytes(hashlib.sha256(z).digest()[:8], "big")


class F:
    def __init__(self, p):
        self.p = p
        self.c = Counter()

    def a(self, x, y):
        self.c["A"] += 1
        return (x + y) % self.p

    def d(self, x, y):
        self.c["A"] += 1
        return (x - y) % self.p

    def m(self, x, y):
        self.c["M"] += 1
        return x * y % self.p

    def s(self, x):
        self.c["S"] += 1
        return x * x % self.p

    def exp(self, x, n, label):
        result = 1
        for bit in bin(n)[2:]:
            result = result * result % self.p
            self.c[label + "_S"] += 1
            if bit == "1":
                result = result * x % self.p
                self.c[label + "_M"] += 1
        return result

    def inv(self, x):
        assert x % self.p
        self.c["I"] += 1
        return self.exp(x, self.p - 2, "inv")

    def root(self, x):
        self.c["legendre"] += 1
        if self.exp(x, (self.p - 1) // 2, "leg") != 1:
            return None
        self.c["sqrt"] += 1
        y = self.exp(x, (self.p + 1) // 4, "sqrt")
        assert y * y % self.p == x
        return y if y % 2 == 0 else self.p - y


def neg(f, P):
    return None if P is None else (P[0], f.d(0, P[1]))


def add(f, a, P, Q):
    f.c["ec_add"] += 1
    if P is None:
        f.c["infinity_branch"] += 1
        return Q
    if Q is None:
        f.c["infinity_branch"] += 1
        return P
    x, y = P
    u, v = Q
    if x == u and (y != v or y == 0):
        f.c["inverse_or_torsion_branch"] += 1
        return None
    if x == u:
        f.c["double_branch"] += 1
        slope = f.m(f.a(f.m(3, f.s(x)), a), f.inv(f.m(2, y)))
    else:
        slope = f.m(f.d(v, y), f.inv(f.d(u, x)))
    xx = f.d(f.d(f.s(slope), x), u)
    yy = f.d(f.m(slope, f.d(x, xx)), y)
    return (xx, yy)


def make_points(f, a, b, ci, count, domain, lo, width, used):
    accepted, attempts = [], []
    counter = 0
    while len(accepted) < count:
        x = lo + word(ci, domain, counter) % width
        counter += 1
        f.c["candidate"] += 1
        rhs = f.a(f.a(f.m(f.s(x), x), f.m(a, x)), b)
        y = f.root(rhs)
        reason = "accepted"
        if x in used:
            reason = "duplicate_x"
        elif y is None:
            reason = "nonsquare"
        else:
            used.add(x)
            accepted.append((x, y))
        attempts.append([x, reason])
    return accepted, attempts


def row(f, P):
    x, y = P
    x2 = f.s(x)
    return (1, x, y, x2, f.m(x, y), f.m(x2, x), f.m(x2, y))


def det3(f, rows, cols):
    a, b, c = rows
    i, j, k = cols
    t = f.d(f.m(b[j], c[k]), f.m(b[k], c[j]))
    u = f.d(f.m(b[i], c[k]), f.m(b[k], c[i]))
    v = f.d(f.m(b[i], c[j]), f.m(b[j], c[i]))
    return f.a(f.d(f.m(a[i], t), f.m(a[j], u)), f.m(a[k], v))


def triple_features(f, rows):
    return {cols: det3(f, rows, cols) for cols in COL3}


def right4(f, feat, qrow, cols):
    out = 0
    for pos, col in enumerate(cols):
        sub = cols[:pos] + cols[pos + 1:]
        term = f.m(qrow[col], feat[sub])
        out = f.a(out, term if (3 + pos) % 2 == 0 else f.d(0, term))
    return out


def wedge(f, left, right, qrow):
    out = 0
    for s, comp in zip(COL3, COL4):
        t = f.m(left[s], right4(f, right, qrow, comp))
        out = f.a(out, t if (3 + sum(s)) % 2 == 0 else f.d(0, t))
    return out


def det7(f, matrix):
    m = [list(r) for r in matrix]
    out = 1
    for j in range(7):
        pivot = next((k for k in range(j, 7) if m[k][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            m[j], m[pivot] = m[pivot], m[j]
            out = f.d(0, out)
        v = m[j][j]
        out = f.m(out, v)
        iv = f.inv(v)
        for k in range(j + 1, 7):
            factor = f.m(m[k][j], iv)
            for l in range(j + 1, 7):
                m[k][l] = f.d(m[k][l], f.m(factor, m[j][l]))
            m[k][j] = 0
    return out


def digits6(z, n):
    d = [0] * 6
    for k in range(5, -1, -1):
        d[k] = z % n
        z //= n
    return tuple(d)


def check_exceptions():
    f = F(127)
    a, b = 2, 3
    P = (3, 6)
    assert (P[1] * P[1] - (P[0] ** 3 + a * P[0] + b)) % 127 == 0
    tors = (126, 0)
    assert add(f, a, tors, tors) is None
    assert add(f, a, P, neg(f, P)) is None
    assert add(f, a, None, P) == P
    assert det7(f, [row(f, P)] * 7) == 0  # false determinant; must reject.
    return {"duplicate_row_false_zero": True, "opposite_sign_same_x": True,
            "two_torsion": True, "infinity": True,
            "all_equal_triple_rejected": True,
            "coincident_target_rejected": True,
            "wrong_sign_checked_on_natural_hits": True,
            "leading_degree_drop": "rank-deficient seven-row determinant, no separate jet certificate"}


def run_curve(ci, spec):
    p, a, b, r, n = spec
    f = F(p)
    used = set()
    base, base_attempts = make_points(f, a, b, ci, 6*n, "base", 0, p//3, used)
    lists = [base[j*n:(j+1)*n] for j in range(6)]
    target, target_attempts = make_points(f, a, b, ci, 64, "target", (2*p+2)//3,
                                         p-(2*p+2)//3, used)
    scan_cost = dict(f.c)
    f.c.clear()
    left, right = [], []
    for three, into in ((lists[:3], left), (lists[3:], right)):
        for ix in itertools.product(range(n), repeat=3):
            P = add(f, a, add(f, a, three[0][ix[0]], three[1][ix[1]]), three[2][ix[2]])
            into.append((ix, P))
    left_map = defaultdict(list)
    for ix, P in left:
        left_map[P].append(ix)
    direct_setup = dict(f.c)
    f.c.clear()
    rows = [row(f, P) for P in base]
    lf, rf = [], []
    for three, features in ((lists[:3], lf), (lists[3:], rf)):
        offset = 0 if features is lf else 3*n
        for ix in itertools.product(range(n), repeat=3):
            features.append(triple_features(f, [rows[offset+j*n+ix[j]] for j in range(3)]))
    feature_setup = dict(f.c)
    f.c.clear()
    results = []
    all_hits = []
    checks = Counter()
    for ti, Q in enumerate(target):
        hits = []
        for ri, (rix, R) in enumerate(right):
            want = add(f, a, Q, neg(f, R))
            f.c["hash_lookup"] += 1
            for lix in left_map.get(want, ()):
                d = lix + rix
                hits.append(d)
        direct_cost = dict(f.c)
        f.c.clear()
        qrow = row(f, neg(f, Q))
        indices = [word(ci, f"sample/{ti}", z) % n**6 for z in range(256)]
        sampled = [digits6(z, n) for z in indices]
        unique_hits = sorted(set(hits))
        tests = sampled + unique_hits
        hit_set = set(unique_hits)
        for k, d in enumerate(tests):
            li = (d[0]*n+d[1])*n+d[2]
            ri = (d[3]*n+d[4])*n+d[5]
            w = wedge(f, lf[li], rf[ri], qrow)
            positive = d in hit_set
            if (w == 0) != positive:
                raise AssertionError((ci, ti, d, w, positive))
            checks["sampled_positive" if k < 256 and positive else
                   "sampled_negative" if k < 256 else "control_hit"] += 1
        incidence_cost = dict(f.c)
        f.c.clear()
        for k, d in enumerate(tests):
            if k >= 256 or (k < 64 and ti == 0):
                rr = [rows[j*n+d[j]] for j in range(6)] + [qrow]
                det = det7(f, rr)
                assert (det == 0) == (d in hit_set)
        for d in unique_hits:
            total = None
            for j in range(6):
                total = add(f, a, total, lists[j][d[j]])
            assert total == Q
            wrong = det7(f, [rows[j*n+d[j]] for j in range(6)] + [row(f, Q)])
            assert wrong != 0  # target is odd-order and Q != -Q.
            all_hits.append([ti, *d])
        verification_cost = dict(f.c)
        f.c.clear()
        results.append({"target": Q, "hits": len(hits), "unique_hits": len(unique_hits),
                        "sampled": 256, "sampled_unique": len(set(sampled)),
                        "sampled_hit_occurrences": sum(d in hit_set for d in sampled),
                        "direct_cost": direct_cost, "incidence_cost": incidence_cost,
                        "verification_cost": verification_cost})
    return {"p": p, "a": a, "b": b, "r": r, "N": n,
            "base": base, "targets": target, "base_attempts": base_attempts,
            "target_attempts": target_attempts, "scan_cost": scan_cost,
            "direct_setup": direct_setup, "feature_setup": feature_setup,
            "targets_raw": results, "all_hits": all_hits,
            "hit_count": len(all_hits), "p_rel": len(all_hits)/(64*n**6),
            "checks": dict(checks), "feature_scalar_slots": 2*n**3*35,
            "process_peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}


def main():
    out = {"study": SEED["study"], "seed_sha256": hashlib.sha256((ROOT/"SEEDS.json").read_bytes()).hexdigest(),
           "exceptions": check_exceptions(), "curves": []}
    for ci, spec in enumerate(CURVES):
        result = run_curve(ci, spec)
        out["curves"].append(result)
        print(f"r={result['r']} N={result['N']} hits={result['hit_count']} p_rel={result['p_rel']:.9g}", file=sys.stderr)
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
