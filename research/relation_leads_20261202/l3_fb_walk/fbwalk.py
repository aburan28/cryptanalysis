#!/usr/bin/env python3
"""L3 of REL-LEADS-20261202: factor-base-step walks ("rho that harvests relations").

A parallel collision search (16 interleaved walkers, distinguished points)
on a prime-order curve E(F_p), whose 32 steps are r factor-base points F_j
of unknown logarithm and 32 - r known combinations c P + d Q.  Every walk
point is W = a P + b Q + sum_j c_j F_j with (a, b, c) tracked.  Two walkers
meeting at a distinguished point give one relation
    (a1 - a2) + k (b1 - b2) + sum_j (c1_j - c2_j) u_j = 0  (mod q),
k = log_P Q and u_j = log_P F_j unknown.  Relations are eliminated
incrementally (u columns first); k is determined once a reduced row has no
u coefficient and a non-zero b coefficient, and is then checked by scalar
multiplication.  r = 0 is plain rho with the same r-adding walk: the matched
reference inside the same code.

Counted cost: one group operation per walk step, plus the double-and-add
operations of every walk start (two scalar multiplications) and of the
known steps' construction; the final verification is not charged.

Frozen protocol: ../PROTOCOL.md section 3; seeds: ../seed_manifest.json.
Usage: python3 fbwalk.py [--quick] [--out results.json]
"""
import argparse
import hashlib
import json
import math
import random
import sys
import time

import cypari2

PARI = cypari2.Pari()
MASTER = "0x52454c4c45414453"
STUDY = "REL-LEADS-20261202"
WALKERS = 16
NSTEPS = 32


def stream(replicate, instance, phase, name):
    h = hashlib.sha256(f"{MASTER}|{STUDY}|{replicate}|{instance}|{phase}|{name}".encode()).digest()
    return random.Random(int.from_bytes(h[:8], "big"))


class Curve:
    """y^2 = x^3 + a x + b over F_p, affine points as (x, y), None = O."""

    def __init__(self, p, a, b):
        self.p, self.a, self.b = p, a, b
        self.ops = 0

    def add(self, P, Q):
        self.ops += 1
        if P is None:
            return Q
        if Q is None:
            return P
        p = self.p
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            lam = (3 * x1 * x1 + self.a) * pow(2 * y1, -1, p) % p
        else:
            lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
        x3 = (lam * lam - x1 - x2) % p
        return (x3, (lam * (x1 - x3) - y1) % p)

    def mul(self, k, P):
        R = None
        A = P
        while k:
            if k & 1:
                R = self.add(R, A)
            k >>= 1
            if k:
                A = self.add(A, A)
        return R

    def sqrt(self, v):
        v %= self.p
        if v == 0:
            return 0
        if pow(v, (self.p - 1) // 2, self.p) != 1:
            return None
        return int(PARI(f"lift(sqrt(Mod({v},{self.p})))"))


def prime_order_curve(bits, rng):
    """First prime p >= 2^bits + offset with a prime-order curve; returns (curve, q, P)."""
    offset = rng.randrange(1, 1 << (bits - 2))
    p = int(PARI(f"nextprime({(1 << bits) + offset})"))
    while True:
        a, b = rng.randrange(p), rng.randrange(p)
        if (4 * a ** 3 + 27 * b ** 2) % p == 0:
            continue
        q = int(PARI(f"ellcard(ellinit([{a},{b}],{p}))"))
        if q > 3 and int(PARI(f"isprime({q})")):
            E = Curve(p, a, b)
            while True:
                x = rng.randrange(p)
                y = E.sqrt(x ** 3 + a * x + b)
                if y is not None:
                    return E, q, (x, y)


def factor_base(E, r):
    """The r points of smallest abscissa x >= 1 on E, canonical ordinate."""
    pts = []
    x = 1
    while len(pts) < r:
        y = E.sqrt(x ** 3 + E.a * x + E.b)
        if y not in (None, 0):
            pts.append((x, min(y, E.p - y)))
        x += 1
    return pts


def mix(x):
    return (x * 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF


def solve_one(E, q, P, Q, k_secret, r, fb, known, rng_walk, dp_bits, max_restarts=10**6):
    """One target: returns dict with counted ops, collisions, relations used, recovered k."""
    p = E.p
    ops0 = E.ops
    steps = []  # (point, a, b, j or -1)
    for j in range(r):
        steps.append((fb[j], 0, 0, j))
    for (c, d, pt) in known[: NSTEPS - r]:
        steps.append((pt, c, d, -1))
    dp_mask = (1 << dp_bits) - 1
    cap = 20 << dp_bits
    table = {}
    # incremental echelon over columns u_0..u_{r-1}, then the b column
    pivots = {}  # column -> row (list of length r+2: u..., b, a)
    rows_used = 0
    collisions = 0
    restarts = 0

    # Trail starts: walker i starts at a_i P + b_i Q (two scalar
    # multiplications, charged once), and every later trail of that walker
    # starts one addition further along s_i -> s_i + T, T = tP + uQ fixed
    # (the lab's rule: "walk starts cost one addition each").
    t_a, t_b = rng_walk.randrange(1, q), rng_walk.randrange(1, q)
    T = E.add(E.mul(t_a, P), E.mul(t_b, Q))
    starts = []
    for _ in range(WALKERS):
        a0, b0 = rng_walk.randrange(q), rng_walk.randrange(q)
        starts.append([E.add(E.mul(a0, P), E.mul(b0, Q)), a0, b0])

    def new_walker(i):
        nonlocal restarts
        restarts += 1
        s = starts[i]
        s[0] = E.add(s[0], T)
        s[1] = (s[1] + t_a) % q
        s[2] = (s[2] + t_b) % q
        return [s[0], s[1], s[2], [0] * r, 0]

    def add_relation(row):
        """row = [u_0..u_{r-1}, b, a] mod q; returns k or None."""
        row = [v % q for v in row]
        for col in range(r + 1):
            if row[col] == 0:
                continue
            if col in pivots:
                piv = pivots[col]
                f = row[col]
                row = [(x - f * y) % q for x, y in zip(row, piv)]
                continue
            inv = pow(row[col], -1, q)
            row = [x * inv % q for x in row]
            # keep the echelon reduced on this new pivot column
            for c2, prow in list(pivots.items()):
                if prow[col]:
                    f = prow[col]
                    pivots[c2] = [(x - f * y) % q for x, y in zip(prow, row)]
            pivots[col] = row
            break
        piv_b = pivots.get(r)
        if piv_b is not None and all(piv_b[j] == 0 for j in range(r)):
            # b + a/... : row normalised so b-coefficient is 1: k + a_coef = 0
            return (-piv_b[r + 1]) % q
        return None

    walkers = [new_walker(i) for i in range(WALKERS)]
    k_found = None
    while k_found is None:
        for wi in range(WALKERS):
            w = walkers[wi]
            W = w[0]
            if W is None:
                walkers[wi] = new_walker(wi)
                continue
            if (mix(W[0]) >> 40) & dp_mask == 0:
                key = W[0] * 2 + (W[1] & 1)
                rec = (w[1], w[2], tuple(w[3]))
                if key in table and table[key] != rec:
                    o = table[key]
                    collisions += 1
                    row = [w[3][j] - o[2][j] for j in range(r)] + [w[2] - o[1], w[1] - o[0]]
                    if any(v % q for v in row):
                        rows_used += 1
                        k = add_relation(row)
                        if k is not None:
                            k_found = k
                            break
                elif key not in table:
                    table[key] = rec
                walkers[wi] = new_walker(wi)
                continue
            if w[4] > cap:
                walkers[wi] = new_walker(wi)
                continue
            pt, sa, sb, sj = steps[mix(W[0]) % NSTEPS]
            w[0] = E.add(W, pt)
            w[1] = (w[1] + sa) % q
            w[2] = (w[2] + sb) % q
            if sj >= 0:
                w[3][sj] += 1
            w[4] += 1
        if restarts > max_restarts:
            break
    ops = E.ops - ops0
    ok = k_found is not None and E.mul(k_found, P) == Q
    E.ops = ops0 + ops  # verification not charged
    return {"ops": ops, "S": ops / math.sqrt(q), "collisions": collisions, "relations": rows_used,
            "restarts": restarts, "k_ok": ok, "k_matches_planted": k_found == k_secret}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="2 targets per cell, q = 2^20 only")
    ap.add_argument("--out", default="results.json")
    ap.add_argument("--bits", default="20,22,24,26")
    ap.add_argument("--targets", type=int, default=24)
    args = ap.parse_args()
    bits_list = [20] if args.quick else [int(b) for b in args.bits.split(",")]
    ntargets = 2 if args.quick else args.targets
    arms = [0, 1, 3, 7, 15, 31]
    out = {"schema": "rel-leads-l3/v1", "study": STUDY, "master_seed": MASTER, "walkers": WALKERS,
           "steps": NSTEPS, "arms_r": arms, "instances": []}
    for bits in bits_list:
        inst = f"q{bits}"
        E, q, P = prime_order_curve(bits, stream(1, inst, "walk", "curve"))
        fb = factor_base(E, max(arms))
        srng = stream(1, inst, "walk", "steps")
        known = []
        for _ in range(NSTEPS):
            c, d = srng.randrange(q), srng.randrange(q)
            known.append((c, d, None))
        trng = stream(1, inst, "walk", "targets")
        ks = [trng.randrange(1, q) for _ in range(ntargets)]
        dp_bits = max(1, int(math.log2(q)) // 4)
        inst_rec = {"instance": inst, "p": E.p, "a": E.a, "b": E.b, "q": q, "P": list(P),
                    "dp_bits": dp_bits, "fb_abscissae": [pt[0] for pt in fb], "cells": []}
        t0 = time.time()
        for ti, k in enumerate(ks):
            E.ops = 0
            Q = E.mul(k, P)
            # known steps c P + d Q depend on the target; built per target and charged
            built = []
            for (c, d, _) in known:
                built.append((c, d, E.add(E.mul(c, P), E.mul(d, Q))))
            setup_ops = E.ops
            for r in arms:
                E.ops = 0
                wr = stream(1, inst, "walk", f"walks|r{r}|t{ti}")
                res = solve_one(E, q, P, Q, k, r, fb, built, wr, dp_bits)
                res.update({"r": r, "target_index": ti, "setup_ops": setup_ops})
                inst_rec["cells"].append(res)
                if not res["k_ok"]:
                    print(f"INVALID {inst} r={r} target {ti}", file=sys.stderr)
            print(f"{inst} target {ti + 1}/{len(ks)} done ({time.time() - t0:.0f}s)", file=sys.stderr)
        out["instances"].append(inst_rec)
        with open(args.out, "w") as f:
            json.dump(out, f, indent=1)
    # summary
    for inst in out["instances"]:
        base = {c["target_index"]: c["ops"] for c in inst["cells"] if c["r"] == 0}
        print(f"{inst['instance']}: q={inst['q']}")
        for r in arms:
            cs = [c for c in inst["cells"] if c["r"] == r]
            ratios = [c["ops"] / base[c["target_index"]] for c in cs]
            gm = math.exp(sum(math.log(x) for x in ratios) / len(ratios))
            print(f"  r={r:2d} mean S={sum(c['S'] for c in cs) / len(cs):7.2f} "
                  f"geomean ops ratio vs r=0 = {gm:6.2f} (sqrt(r+1) = {math.sqrt(r + 1):5.2f}) "
                  f"relations={sum(c['relations'] for c in cs) / len(cs):5.1f} "
                  f"all_ok={all(c['k_ok'] for c in cs)}")


if __name__ == "__main__":
    main()
