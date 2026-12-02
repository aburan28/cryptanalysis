#!/usr/bin/env python3
"""L2 of REL-LEADS-20261202: harvesting factor-base relations across many lifts.

E/F_p of prime order q; factor base F = points with integer abscissa in
[0, B_fb), B_fb = ceil(sqrt p).  Each lift is the Weierstrass curve
E~: y^2 = x^3 + A~ x + B~ over Q through two integer lifts (x_a, Y_a),
(x_b, Y_b) of factor-base points (Y = +-y or +-y - p, from the stream), so
A~ = A, B~ = B mod p.  The harvest T is every rational point of E~ with
integral abscissa in [0, B_fb): exactly the small-abscissa points that
reduce into F.  For |T| >= 3, integer relations sum n_i T_i = O are found
from the canonical-height Gram matrix (PARI ellheightmatrix, qflllgram),
verified exactly over Q (elladd / ellmul), reduced and verified again in
E(F_p), classified as `collinear` (three points, n = +-1: a line over Q,
hence a line relation mod p) or `other`, and added to an incremental
echelon over F_q on the factor-base columns (one column per abscissa,
negation folded).

Reference: the mod-p line relations among F (pairs whose third collinear
point is in F), counted exactly.

Frozen protocol: ../PROTOCOL.md section 2; seeds: ../seed_manifest.json.
Usage: python3 harvest.py [--quick] [--out results.json]
"""
import argparse
import hashlib
import json
import math
import random
import sys
import time
from fractions import Fraction
from itertools import product

import cypari2

PARI = cypari2.Pari()
PARI.allocatemem(2 * 10**9)
PARI.set_real_precision(150)
MASTER = "0x52454c4c45414453"
STUDY = "REL-LEADS-20261202"


def stream(replicate, instance, phase, name):
    h = hashlib.sha256(f"{MASTER}|{STUDY}|{replicate}|{instance}|{phase}|{name}".encode()).digest()
    return random.Random(int.from_bytes(h[:8], "big"))


def sqrt_mod(v, p):
    v %= p
    if v == 0:
        return 0
    if pow(v, (p - 1) // 2, p) != 1:
        return None
    return int(PARI(f"lift(sqrt(Mod({v},{p})))"))


def ec_add(P, Q, a, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def ec_mul(k, P, a, p):
    if k < 0:
        k = -k
        P = None if P is None else (P[0], (-P[1]) % p)
    R = None
    while k:
        if k & 1:
            R = ec_add(R, P, a, p)
        k >>= 1
        if k:
            P = ec_add(P, P, a, p)
    return R


def rational_sqrt(fr):
    """sqrt of a non-negative Fraction if it is a rational square, else None."""
    if fr < 0:
        return None
    n, d = fr.numerator, fr.denominator
    rn, rd = math.isqrt(n), math.isqrt(d)
    if rn * rn == n and rd * rd == d:
        return Fraction(rn, rd)
    return None


class Echelon:
    """Incremental row echelon over F_q; rank of the relation rows."""

    def __init__(self, q):
        self.q = q
        self.piv = {}

    def add(self, row):
        q = self.q
        row = {c: v % q for c, v in row.items() if v % q}
        while row:
            c = min(row)
            if c not in self.piv:
                inv = pow(row[c], -1, q)
                self.piv[c] = {k: v * inv % q for k, v in row.items()}
                return True
            f = row[c]
            for k, v in self.piv[c].items():
                row[k] = (row.get(k, 0) - f * v) % q
                if row[k] == 0:
                    del row[k]
        return False

    @property
    def rank(self):
        return len(self.piv)


def prime_order_curve(bits, rng):
    offset = rng.randrange(1, 1 << (bits - 2))
    p = int(PARI(f"nextprime({(1 << bits) + offset})"))
    while True:
        a, b = rng.randrange(p), rng.randrange(p)
        if (4 * a ** 3 + 27 * b ** 2) % p == 0:
            continue
        q = int(PARI(f"ellcard(ellinit([{a},{b}],{p}))"))
        if q > 16 and int(PARI(f"isprime({q})")):
            return p, a, b, q


def frac_mod(fr, p):
    return fr.numerator * pow(fr.denominator, -1, p) % p


def pari_frac(fr):
    return f"({fr.numerator})/({fr.denominator})"


def relations_on_lift(At, Bt, pts):
    """Integer relations among rational points `pts` [(x, y) Fractions] on y^2 = x^3 + At x + Bt.

    Returns a list of coefficient vectors n (verified exactly over Q: sum n_i P_i is torsion),
    a basis of short kernel vectors from LLL on the height Gram matrix, plus the numerical rank.
    """
    E = PARI(f"ellinit([{pari_frac(At)},{pari_frac(Bt)}])")
    P = [PARI(f"[{pari_frac(x)},{pari_frac(y)}]") for x, y in pts]
    k = len(P)
    G = PARI.ellheightmatrix(E, PARI.Vec(P) if False else P)
    # numerical rank from the eigenvalues of the Gram matrix
    eig = [float(v) for v in PARI.qfjacobi(G)[0]]
    scale = max(abs(v) for v in eig) or 1.0
    num_rank = sum(1 for v in eig if v > 1e-12 * scale)
    found = []
    if num_rank < k:
        # an integer relation among the Gram columns (G n = 0), by lindep at
        # high precision; exact verification decides
        try:
            n = [int(v) for v in PARI.lindep(G)]
        except cypari2.PariError:
            n = []
        # a lindep vector is only a candidate: bounded (|n_i| <= 64) and
        # verified exactly; a spurious large vector is discarded
        if any(n) and max(abs(v) for v in n) <= 64:
            try:
                S = PARI("[0]")
                for ni, Pi in zip(n, P):
                    if ni:
                        S = PARI.elladd(E, S, PARI.ellmul(E, Pi, ni))
                if S == PARI("[0]") or int(PARI.ellorder(E, S)) > 0:
                    found.append(n)
            except cypari2.PariError:
                pass
    # brute force over |n_i| <= 4 for small harvests (catches what LLL leaves)
    if k <= 5 and num_rank < k:
        seen = {tuple(n) for n in found}
        Gf = [[float(G[i, j]) for j in range(k)] for i in range(k)]
        for n in product(range(-4, 5), repeat=k):
            if not any(n):
                continue
            first = next(v for v in n if v)
            if first < 0:
                continue
            val = sum(n[i] * Gf[i][j] * n[j] for i in range(k) for j in range(k))
            if abs(val) > 1e-8 * scale:
                continue
            if tuple(n) in seen:
                continue
            try:
                S = PARI("[0]")
                for ni, Pi in zip(n, P):
                    if ni:
                        S = PARI.elladd(E, S, PARI.ellmul(E, Pi, ni))
            except cypari2.PariError:
                continue
            if S == PARI("[0]") or int(PARI.ellorder(E, S)) > 0:
                found.append(list(n))
                seen.add(tuple(n))
    return found, num_rank


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--out", default="results.json")
    ap.add_argument("--bits", default="10,12,14,16,18,20")
    ap.add_argument("--lifts", type=int, default=2000)
    args = ap.parse_args()
    bits_list = [10] if args.quick else [int(b) for b in args.bits.split(",")]
    nlifts = 100 if args.quick else args.lifts
    out = {"schema": "rel-leads-l2/v1", "study": STUDY, "master_seed": MASTER, "instances": []}
    for bits in bits_list:
        t0 = time.time()
        inst = f"b{bits}"
        p, a, b, q = prime_order_curve(bits, stream(1, inst, "harvest", "curve"))
        bfb = math.isqrt(p - 1) + 1  # ceil(sqrt p) for non-square p
        xs = []
        ycan = {}
        for x in range(bfb):
            y = sqrt_mod(x ** 3 + a * x + b, p)
            if y not in (None, 0):
                xs.append(x)
                ycan[x] = min(y, p - y)
        col = {x: i for i, x in enumerate(xs)}
        # reference: mod-p line relations among F (unordered collinear triples inside F)
        line_triples = set()
        for i, xa in enumerate(xs):
            for xb in xs[i + 1:]:
                for sa in (1, -1):
                    Pa = (xa, ycan[xa] if sa == 1 else p - ycan[xa])
                    Pb = (xb, ycan[xb])
                    R = ec_add(Pa, Pb, a, p)
                    if R is not None and R[0] in col and R[0] not in (xa, xb):
                        line_triples.add(tuple(sorted((xa, xb, R[0]))))
        line_ech = Echelon(q)
        for (x1, x2, x3) in sorted(line_triples):
            # find the signs: e1 F1 + e2 F2 + e3 F3 = O
            for s1, s2, s3 in product((1, -1), repeat=3):
                Pt = [(xx, ycan[xx] if s == 1 else p - ycan[xx]) for xx, s in ((x1, s1), (x2, s2), (x3, s3))]
                if ec_add(ec_add(Pt[0], Pt[1], a, p), Pt[2], a, p) is None:
                    line_ech.add({col[x1]: s1, col[x2]: s2, col[x3]: s3})
                    break
        lrng = stream(1, inst, "harvest", "lifts")
        specs = []
        for _ in range(nlifts):
            ia, ib = lrng.sample(range(len(xs)), 2)
            specs.append((xs[ia], xs[ib], lrng.randrange(4), lrng.randrange(4)))
        ech = Echelon(q)
        # Positive control: on the first 20 lifts, append two points that are
        # dependent by construction, -(T_a + T_b) and 2 T_a - T_b (group law
        # over Q), and require the detector to find and verify relations.
        controls = {"lifts": 0, "found": 0, "missed": 0}
        for (xa, xb, ca, cb) in specs[:20]:
            def lift_y0(x, c):
                y = ycan[x] if c < 2 else p - ycan[x]
                return y if c % 2 == 0 else y - p
            Ya, Yb = lift_y0(xa, ca), lift_y0(xb, cb)
            At = Fraction((Ya * Ya - xa ** 3) - (Yb * Yb - xb ** 3), xa - xb)
            Bt = Ya * Ya - xa ** 3 - At * xa
            Et = PARI(f"ellinit([{pari_frac(At)},{pari_frac(Bt)}])")
            Pa = PARI(f"[{xa},{Ya}]")
            Pb = PARI(f"[{xb},{Yb}]")
            extra = [PARI.ellneg(Et, PARI.elladd(Et, Pa, Pb)), PARI.ellsub(Et, PARI.ellmul(Et, Pa, 2), Pb)]
            pts = [(Fraction(xa), Fraction(Ya)), (Fraction(xb), Fraction(Yb))]
            for X in extra:
                if X == PARI("[0]"):
                    continue
                pts.append((Fraction(str(X[0])), Fraction(str(X[1]))))
            rels, _ = relations_on_lift(At, Bt, pts)
            controls["lifts"] += 1
            if len(rels) >= len(pts) - 2:
                controls["found"] += 1
            else:
                controls["missed"] += 1
        rec_controls = controls
        distinct = set()
        rec = {"instance": inst, "p": p, "a": a, "b": b, "q": q, "B_fb": bfb, "fb_columns": len(xs),
               "line_triples_mod_p": len(line_triples), "line_relation_rank_mod_q": line_ech.rank,
               "lifts": nlifts, "harvest_size_hist": {}, "lifts_with_extra_points": 0,
               "lifts_rank_deficient": 0, "relations": {"collinear": 0, "other": 0},
               "relations_verified_mod_p": 0, "relations_failed_mod_p": 0, "examples": [],
               "positive_control": rec_controls}
        for (xa, xb, ca, cb) in specs:
            def lift_y(x, c):
                y = ycan[x] if c < 2 else p - ycan[x]
                return y if c % 2 == 0 else y - p
            Ya, Yb = lift_y(xa, ca), lift_y(xb, cb)
            At = Fraction((Ya * Ya - xa ** 3) - (Yb * Yb - xb ** 3), xa - xb)
            Bt = Ya * Ya - xa ** 3 - At * xa
            assert frac_mod(At, p) == a % p and frac_mod(Bt, p) == b % p, "lift does not reduce to E"
            # rhs(x) = (D x^3 + nA x + nB) / D over a common denominator D > 0:
            # a rational square iff N(x) * D is a perfect square (exact integers).
            D = At.denominator * Bt.denominator // math.gcd(At.denominator, Bt.denominator)
            nA, nB = At.numerator * (D // At.denominator), Bt.numerator * (D // Bt.denominator)
            T = []
            for x in range(bfb):
                N = D * x ** 3 + nA * x + nB
                if N <= 0:
                    continue
                s2 = N * D
                rt = math.isqrt(s2)
                if rt * rt == s2:
                    y = Fraction(rt, D)
                    assert y * y == x ** 3 + At * x + Bt
                    T.append((Fraction(x), y))
            hk = str(len(T))
            rec["harvest_size_hist"][hk] = rec["harvest_size_hist"].get(hk, 0) + 1
            assert {int(x) for x, _ in T} >= {xa, xb}, "forced points missing from the harvest"
            if len(T) >= 3:
                rec["lifts_with_extra_points"] += 1
                rels, num_rank = relations_on_lift(At, Bt, T)
                if num_rank < len(T):
                    rec["lifts_rank_deficient"] += 1
                    # independent relations on this lift, and how many of them
                    # the collinear triples (lines over Q) already span
                    d = len(T) - num_rank
                    Et = PARI(f"ellinit([{pari_frac(At)},{pari_frac(Bt)}])")
                    Pq = [PARI(f"[{pari_frac(x)},{pari_frac(y)}]") for x, y in T]
                    col_vecs = []
                    for i in range(len(T)):
                        for j in range(i + 1, len(T)):
                            for l in range(j + 1, len(T)):
                                for sj, sl in product((1, -1), repeat=2):
                                    S = PARI.elladd(Et, PARI.elladd(Et, Pq[i], PARI.ellmul(Et, Pq[j], sj)),
                                                    PARI.ellmul(Et, Pq[l], sl))
                                    if S == PARI("[0]"):
                                        v = [0] * len(T)
                                        v[i], v[j], v[l] = 1, sj, sl
                                        col_vecs.append(v)
                    rank_col = int(PARI.matrank(PARI.matrix(len(col_vecs), len(T), [x for v in col_vecs for x in v]))) if col_vecs else 0
                    rec["independent_relations"] = rec.get("independent_relations", 0) + d
                    rec["independent_collinear"] = rec.get("independent_collinear", 0) + rank_col
                    rec["independent_not_collinear"] = rec.get("independent_not_collinear", 0) + (d - rank_col)
                    if d - rank_col > 0 and len(rec.setdefault("non_collinear_examples", [])) < 5:
                        rec["non_collinear_examples"].append({"A~": str(At), "B~": str(Bt), "points": [[str(x), str(y)] for x, y in T], "relations": rels})
                for n in rels:
                    # reduce mod p and verify in E(F_p)
                    S = None
                    row = {}
                    for ni, (x, y) in zip(n, T):
                        if ni == 0:
                            continue
                        xm, ym = int(x) % p, frac_mod(y, p)
                        S = ec_add(S, ec_mul(ni, (xm, ym), a, p), a, p)
                        sgn = 1 if ym == ycan[int(x)] else -1
                        row[col[int(x)]] = row.get(col[int(x)], 0) + sgn * ni
                    if S is None:
                        rec["relations_verified_mod_p"] += 1
                    else:
                        rec["relations_failed_mod_p"] += 1
                        continue
                    support = [i for i, v in enumerate(n) if v]
                    kind = "collinear" if len(support) == 3 and all(abs(n[i]) == 1 for i in support) else "other"
                    rec["relations"][kind] += 1
                    key = tuple(sorted((c, v % q) for c, v in row.items() if v % q))
                    if key:
                        lead = key[0][1]
                        inv = pow(lead, -1, q)
                        distinct.add(tuple((c, v * inv % q) for c, v in key))
                    ech.add(row)
                    if len(rec["examples"]) < 5:
                        rec["examples"].append({"A~": str(At), "B~": str(Bt), "points": [[str(x), str(y)] for x, y in T],
                                                "n": n, "kind": kind})
        rec["relation_rank_mod_q"] = ech.rank
        rec["distinct_relations_mod_q"] = len(distinct)
        for k0 in ("independent_relations", "independent_collinear", "independent_not_collinear"):
            rec.setdefault(k0, 0)
        rec["seconds"] = round(time.time() - t0, 1)
        out["instances"].append(rec)
        print(json.dumps({k: rec[k] for k in ("instance", "p", "q", "fb_columns", "line_triples_mod_p",
                                              "line_relation_rank_mod_q", "lifts", "harvest_size_hist",
                                              "lifts_with_extra_points", "lifts_rank_deficient", "relations",
                                              "relations_failed_mod_p", "relation_rank_mod_q", "distinct_relations_mod_q", "independent_relations",
                                              "independent_collinear", "independent_not_collinear", "positive_control", "seconds")}),
              file=sys.stderr)
        with open(args.out, "w") as f:
            json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
