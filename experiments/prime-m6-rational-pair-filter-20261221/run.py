#!/usr/bin/env python3
"""Frozen bounded-height pair-filter screen on public prime-field curves."""
import hashlib
import itertools
import json
import math
import resource
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SEED = json.loads((ROOT / "SEEDS.json").read_text())
MASTER = bytes.fromhex(SEED["master_hex"])
CURVES = [(2579, 983, 1748, 2621, 4),
          (33647, 24268, 14204, 33547, 6),
          (63211, 54713, 13500, 63647, 7),
          (1000003, 484738, 561450, 999377, 10)]


def word(ci, domain, index):
    payload = (MASTER + b"\0" + SEED["study"].encode() + b"\0" +
               str(ci).encode() + b"\0" + domain.encode() + b"\0" +
               index.to_bytes(8, "big"))
    return int.from_bytes(hashlib.sha256(payload).digest()[:8], "big")


class Field:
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

    def exp(self, x, n, tag):
        out = 1
        for bit in bin(n)[2:]:
            out = out*out % self.p
            self.c[tag + "_S"] += 1
            if bit == "1":
                out = out*x % self.p
                self.c[tag + "_M"] += 1
        return out

    def inv(self, x):
        assert x % self.p
        self.c["I"] += 1
        return self.exp(x, self.p-2, "inv")

    def root(self, x):
        self.c["legendre"] += 1
        if self.exp(x, (self.p-1)//2, "leg") != 1:
            return None
        self.c["sqrt"] += 1
        y = self.exp(x, (self.p+1)//4, "sqrt")
        assert y*y % self.p == x
        return y if y % 2 == 0 else self.p-y


def neg(f, P):
    return None if P is None else (P[0], f.d(0, P[1]))


def add(f, a, P, Q):
    f.c["ec_add"] += 1
    if P is None or Q is None:
        f.c["infinity_branch"] += 1
        return Q if P is None else P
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
    return (xx, f.d(f.m(slope, f.d(x, xx)), y))


def points(f, a, b, ci, count, domain, lo, width, used):
    accepted, attempts = [], []
    counter = 0
    while len(accepted) < count:
        x = lo + word(ci, domain, counter) % width
        counter += 1
        f.c["x_candidate"] += 1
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


def reconstruct(f, x, h):
    p = f.p
    if not 2*h*h < p:
        raise ValueError("nonunique rational-height bounds")
    f.c["reconstruction_attempt"] += 1
    if x == 0:
        f.c["reconstruction_success"] += 1
        return (0, 1)
    r0, r1 = p, x
    t0, t1 = 0, 1
    while r1 > h:
        q = r0 // r1
        f.c["euclid_quotient"] += 1
        r0, r1 = r1, r0-q*r1
        t0, t1 = t1, t0-q*t1
        if r1 == 0:
            break
    if r1 == 0 or t1 == 0:
        return None
    aa = r1 if t1 > 0 else -r1
    bb = abs(t1)
    if abs(aa) > h or bb > h:
        return None
    f.c["gcd_test"] += 1
    if math.gcd(aa, bb) != 1:
        return None
    if f.m(x, bb) != aa % p:
        raise AssertionError("Euclid reconstruction mismatch")
    f.c["reconstruction_success"] += 1
    return (aa, bb)


def triple_lists(f, a, B, n):
    out = []
    for start in (0, 3):
        side = []
        for ix in itertools.product(range(n), repeat=3):
            P = add(f, a, add(f, a, B[start][ix[0]], B[start+1][ix[1]]), B[start+2][ix[2]])
            side.append((ix, P))
        out.append(side)
    return out


def pair_lists(f, a, B, n):
    out = []
    for i in range(3):
        side = []
        for j, k in itertools.product(range(n), repeat=2):
            side.append(((j, k), add(f, a, B[2*i][j], B[2*i+1][k])))
        out.append(side)
    return out


def table(f, a, sides):
    index = defaultdict(list)
    for d1, P in sides[0]:
        for d2, Q in sides[1]:
            index[add(f, a, P, Q)].append(d1+d2)
    return index


def probe(f, a, index, right, Q):
    hits = []
    for d3, R in right:
        want = add(f, a, Q, neg(f, R))
        f.c["hash_lookup"] += 1
        for d12 in index.get(want, ()):
            hits.append(d12+d3)
    return sorted(hits)


def sum6(f, a, B, ix):
    total = None
    for i in range(6):
        total = add(f, a, total, B[i][ix[i]])
    return total


def exceptions():
    f = Field(127)
    P, T = (3, 6), (126, 0)
    assert add(f, 2, P, neg(f, P)) is None
    assert add(f, 2, T, T) is None
    assert add(f, 2, None, P) == P
    assert reconstruct(f, 0, 4) == (0, 1)
    try:
        reconstruct(f, 1, 8)
        raise AssertionError("nonunique bound accepted")
    except ValueError:
        pass
    return {"infinity_pair_rejected": True, "opposite_x": True,
            "two_torsion": True, "zero_residue": True,
            "nonunique_bound_rejected": True,
            "duplicate_input_x_rejected_by_generator": True,
            "coincident_target_x_rejected_by_generator": True}


def run_curve(ci, spec):
    p, a, b, r, n = spec
    h = math.isqrt(p//n)
    assert 2*h*h < p
    f = Field(p)
    used = set()
    base, battempts = points(f, a, b, ci, 6*n, "base", 0, p//3, used)
    B = [base[i*n:(i+1)*n] for i in range(6)]
    lo = (2*p+2)//3
    targets, tattempts = points(f, a, b, ci, 64, "target", lo, p-lo, used)
    scan_cost = dict(f.c); f.c.clear()

    pairs = pair_lists(f, a, B, n)
    pair_cost = dict(f.c); f.c.clear()
    rational, random, recon_rows = [], [], []
    for i, side in enumerate(pairs):
        chosen = []
        row = []
        for z, (ix, P) in enumerate(side):
            rr = None if P is None else reconstruct(f, P[0], h)
            if P is None:
                f.c["infinity_pair_reject"] += 1
            row.append([z, ix, P, rr])
            if rr is not None:
                chosen.append((ix, P))
        rational.append(chosen)
        rank = sorted(range(n*n), key=lambda z: (word(ci, f"random-pair/{i}", z), z))
        selected = set(rank[:len(chosen)])
        random.append([side[z] for z in range(n*n) if z in selected])
        recon_rows.append(row)
    selector_cost = dict(f.c); f.c.clear()
    filtered_sets = [{ix for ix, _ in side} for side in rational]
    random_sets = [{ix for ix, _ in side} for side in random]

    left, right = triple_lists(f, a, B, n)
    direct_index = defaultdict(list)
    for ix, P in left:
        direct_index[P].append(ix)
    direct_setup_cost = dict(f.c); f.c.clear()
    ri = table(f, a, rational)
    rational_setup_cost = dict(f.c); f.c.clear()
    xi = table(f, a, random)
    random_setup_cost = dict(f.c); f.c.clear()

    target_rows, full_hits, rat_hits, rnd_hits = [], [], [], []
    for ti, Q in enumerate(targets):
        dh = probe(f, a, direct_index, right, Q)
        dc = dict(f.c); f.c.clear()
        rh = probe(f, a, ri, rational[2], Q)
        rc = dict(f.c); f.c.clear()
        xh = probe(f, a, xi, random[2], Q)
        xc = dict(f.c); f.c.clear()
        expected_r = sorted(d for d in dh if all(d[2*i:2*i+2] in filtered_sets[i] for i in range(3)))
        expected_x = sorted(d for d in dh if all(d[2*i:2*i+2] in random_sets[i] for i in range(3)))
        assert rh == expected_r and xh == expected_x
        for d in dh:
            assert sum6(f, a, B, d) == Q
            full_hits.append([ti, *d])
        for d in rh:
            rat_hits.append([ti, *d])
        for d in xh:
            rnd_hits.append([ti, *d])
        vc = dict(f.c); f.c.clear()
        target_rows.append({"Q": Q, "direct_hits": len(dh), "rational_hits": len(rh),
                            "random_hits": len(xh), "direct_probe_cost": dc,
                            "rational_probe_cost": rc, "random_probe_cost": xc,
                            "verification_cost": vc})
    m = [len(side) for side in rational]
    C = math.prod(m)
    return {"p": p, "a": a, "b": b, "r": r, "N": n, "H": h,
            "base": base, "targets": targets, "base_attempts": battempts,
            "target_attempts": tattempts, "pair_rows": recon_rows,
            "rational_sizes": m, "random_sizes": [len(side) for side in random],
            "scan_cost": scan_cost, "pair_cost": pair_cost, "selector_cost": selector_cost,
            "direct_setup_cost": direct_setup_cost, "rational_setup_cost": rational_setup_cost,
            "random_setup_cost": random_setup_cost, "target_rows": target_rows,
            "all_direct_hits": full_hits, "all_rational_hits": rat_hits,
            "all_random_hits": rnd_hits, "direct_count": len(full_hits),
            "rational_count": len(rat_hits), "random_count": len(rnd_hits),
            "retained_triples": C, "uniform_q_expected_hits_per_query": C/r,
            "uniform_q_queries_for_6n_rows": None if C == 0 else 6*n*r/C,
            "natural_rational_p_rel": None if C == 0 else len(rat_hits)/(64*C),
            "natural_random_p_rel": None if C == 0 else len(rnd_hits)/(64*C),
            "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}


def main():
    out = {"study": SEED["study"],
           "seed_sha256": hashlib.sha256((ROOT/"SEEDS.json").read_bytes()).hexdigest(),
           "exceptions": exceptions(), "curves": []}
    for ci, spec in enumerate(CURVES):
        row = run_curve(ci, spec)
        out["curves"].append(row)
        print(f"r={row['r']} N={row['N']} H={row['H']} m={row['rational_sizes']} "
              f"hits={row['direct_count']}/{row['rational_count']}/{row['random_count']}", file=sys.stderr)
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
