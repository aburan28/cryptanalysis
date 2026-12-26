#!/usr/bin/env python3
"""Frozen cold component screen for target-dependent RR Gram detection."""

import argparse
import itertools
import hashlib
import json
import math
import resource
import sys
import time
from pathlib import Path


CURVES = [
    (4099, 3368, 1303, 4073, 11),
    (65519, 35217, 65113, 65831, 17),
    (131071, 35095, 108302, 131009, 19),
    (524287, 45093, 323012, 524497, 24),
]


class Field:
    def __init__(self, p):
        self.p = p
        self.reset()

    def reset(self):
        self.counts = {k: 0 for k in ("M", "S", "A", "I", "legendre", "sqrt")}

    def add(self, a, b):
        self.counts["A"] += 1
        return (a + b) % self.p

    def sub(self, a, b):
        self.counts["A"] += 1
        return (a - b) % self.p

    def mul(self, a, b):
        self.counts["M"] += 1
        return a * b % self.p

    def sq(self, a):
        self.counts["S"] += 1
        return a * a % self.p

    def exp(self, a, exponent):
        out = 1
        while exponent:
            if exponent & 1:
                out = self.mul(out, a)
            exponent >>= 1
            if exponent:
                a = self.sq(a)
        return out

    def inv(self, a):
        assert a % self.p
        self.counts["I"] += 1
        return self.exp(a, self.p - 2)

    def legendre(self, a):
        self.counts["legendre"] += 1
        return self.exp(a, (self.p - 1) // 2)

    def sqrt(self, a):
        assert self.p % 4 == 3
        self.counts["sqrt"] += 1
        return self.exp(a, (self.p + 1) // 4)


def add_point(F, a, P, Q, branches):
    if P is None:
        branches["identity"] += 1
        return Q
    if Q is None:
        branches["identity"] += 1
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if F.add(y1, y2) == 0:
            branches["inverse"] += 1
            return None
        assert y1 == y2
        branches["doubling"] += 1
        slope = F.mul(F.add(F.mul(3, F.sq(x1)), a), F.inv(F.mul(2, y1)))
    else:
        branches["ordinary"] += 1
        slope = F.mul(F.sub(y2, y1), F.inv(F.sub(x2, x1)))
    x3 = F.sub(F.sub(F.sq(slope), x1), x2)
    y3 = F.sub(F.mul(slope, F.sub(x1, x3)), y1)
    return x3, y3


def point_at_x(F, a, b, x):
    rhs = F.add(F.add(F.mul(F.sq(x), x), F.mul(a, x)), b)
    if rhs == 0:
        return x, 0
    if F.legendre(rhs) != 1:
        return None
    y = F.sqrt(rhs)
    assert F.sq(y) == rhs
    return x, y if y % 2 == 0 else F.p - y


def fp_ops(counts):
    # Inversion exponentiation is already included in M and S.
    return sum(counts[k] for k in ("M", "S", "A"))


def build_inputs(F, a, b, n):
    found = []
    base_x_tests = 0
    for x in range(F.p):
        base_x_tests += 1
        point = point_at_x(F, a, b, x)
        if point is not None:
            found.append(point)
            if len(found) == n + 1:
                break
    assert len(found) == n + 1
    G, base = found[0], found[1:]
    target_x_tests = 0
    for x in range(F.p - 1, -1, -1):
        target_x_tests += 1
        Q = point_at_x(F, a, b, x)
        if Q is not None and Q != G and Q != (G[0], (-G[1]) % F.p) and Q not in base:
            return G, base, Q, base_x_tests, target_x_tests
    raise AssertionError("no out-of-base target")


def mul_point(F, a, P, k, branches):
    out = None
    while k:
        if k & 1:
            out = add_point(F, a, out, P, branches)
        k >>= 1
        if k:
            P = add_point(F, a, P, P, branches)
    return out


def neg(F, P):
    return None if P is None else (P[0], F.sub(0, P[1]))


def seed_coeff(r, i, kind):
    tag = f"prime-m6-gram/1/{r}/{i}/{kind}".encode()
    return int.from_bytes(hashlib.sha256(tag).digest(), "big") % r


def basis(F, P):
    x, y = P
    x2 = F.sq(x)
    return (1, x, y, x2, F.mul(x, y), F.mul(x2, x), F.mul(x2, y))


def basis_derivative(F, a, P):
    x, y = P
    x2 = F.sq(x)
    if y == 0:
        assert (3*x2+a) % F.p != 0
        dx, dy = 0, 1  # y is a local parameter at a nonsingular 2-torsion point.
    else:
        dx = 1
        dy = F.mul(F.add(F.mul(3, x2), a), F.inv(F.mul(2, y)))
    return (0, dx, dy, F.mul(2*x, dx),
            F.add(F.mul(y, dx), F.mul(x, dy)),
            F.mul(3*x2, dx),
            F.add(F.mul(2*x*y, dx), F.mul(x2, dy)))


def eval_matrix(F, a, base, R):
    assert len(base) == len(set(base)), "duplicate base point"
    rows = [[] for _ in range(6)]
    ref = None if R is None else basis(F, R)
    for P in base:
        if R is None:
            vals = basis(F, P)[:6]
        elif P == R:
            vals = basis_derivative(F, a, P)[1:]
        else:
            vals = [F.sub(u, v) for u, v in zip(basis(F, P)[1:], ref[1:])]
        for i, value in enumerate(vals):
            rows[i].append(value)
    return rows


def det(F, matrix):
    n = len(matrix)
    A = [list(row) for row in matrix]
    value = 1
    for col in range(n):
        pivot = next((i for i in range(col, n) if A[i][col] % F.p), None)
        if pivot is None:
            return 0
        if pivot != col:
            A[pivot], A[col] = A[col], A[pivot]
            value = F.sub(0, value)
        d = A[col][col]
        value = F.mul(value, d)
        d_inv = F.inv(d)
        for i in range(col + 1, n):
            factor = F.mul(A[i][col], d_inv)
            for j in range(col + 1, n):
                A[i][j] = F.sub(A[i][j], F.mul(factor, A[col][j]))
            A[i][col] = 0
    return value


def gram_det(F, H):
    G = [[0]*6 for _ in range(6)]
    n = len(H[0])
    for i in range(6):
        for j in range(i, 6):
            value = 0
            for k in range(n):
                value = F.add(value, F.mul(H[i][k], H[j][k]))
            G[i][j] = G[j][i] = value
    return det(F, G)


def support_census(p, a, base):
    F = Field(p)
    branches = {k: 0 for k in ("identity", "inverse", "doubling", "ordinary")}
    support = {}
    visits = 0
    for mask in itertools.combinations(range(len(base)), 6):
        visits += 1
        S = None
        for j in mask:
            S = add_point(F, a, S, base[j], branches)
        support.setdefault(S, mask)
    return support, visits, F.counts, branches


def digest(points):
    h = hashlib.sha256()
    for P in sorted(points, key=lambda v: (-1, -1) if v is None else v):
        h.update(("O" if P is None else f"{P[0]},{P[1]}").encode() + b"\n")
    return h.hexdigest()


def run_curve(params):
    p, a, b, r, n = params
    F = Field(p)
    assert (4*a**3 + 27*b**2) % p
    G, base, Q, base_x_tests, target_x_tests = build_inputs(F, a, b, n)
    input_counts = F.counts.copy()
    support, visits, audit_counts, audit_branches = support_census(p, a, base)
    F.reset()
    branches = {k: 0 for k in ("identity", "inverse", "doubling", "ordinary")}
    natural = []
    for i in range(256):
        aa, bb = seed_coeff(r, i, "a"), seed_coeff(r, i, "b")
        T = add_point(F, a, mul_point(F, a, G, aa, branches),
                      mul_point(F, a, Q, bb, branches), branches)
        R = neg(F, T)
        gd = gram_det(F, eval_matrix(F, a, base, R))
        natural.append({"i": i, "a": aa, "b": bb, "T": T, "R": R,
                        "gram_det": gd, "detector": gd == 0,
                        "truth": T in support,
                        "infinity": R is None,
                        "coincident": R in base})
    trial_counts = F.counts.copy()
    PF = Field(p)
    controls = []
    for T in sorted(support, key=lambda v: (-1, -1) if v is None else v)[:16]:
        R = neg(PF, T)
        H = eval_matrix(PF, a, base, R)
        mask = support[T]
        minor = det(PF, [[H[i][j] for j in mask] for i in range(6)])
        gd = gram_det(PF, H)
        controls.append({"T": T, "R": R, "mask": mask,
                         "minor_det": minor, "gram_det": gd,
                         "infinity": R is None, "coincident": R in base})
        assert minor == 0
    special = {}
    for label, R in (("infinity", None), ("coincident", base[0])):
        special[label] = {"R": R, "gram_det": gram_det(PF, eval_matrix(PF, a, base, R)),
                          "truth": neg(PF, R) in support}
    try:
        eval_matrix(PF, a, base[:5] + [base[0]] + base[6:], base[0])
    except AssertionError:
        special["duplicate_rejected"] = True
    else:
        raise AssertionError("duplicate base accepted")
    nonzero_T = next(T for T in support if T is not None and neg(PF, T) not in support)
    special["wrong_sign"] = {"T": nonzero_T,
                             "wrong_R": nonzero_T,
                             "right_R": neg(PF, nonzero_T),
                             "wrong_truth": neg(PF, nonzero_T) in support,
                             "right_truth": nonzero_T in support}
    return {"p": p, "a": a, "b": b, "r": r, "N": n, "G": G, "Q": Q,
            "base": base, "base_x_tests": base_x_tests,
            "target_x_tests": target_x_tests,
            "support_size": len(support), "support_sha256": digest(support),
            "six_candidates": visits, "geometric_p_rel": len(support)/r,
            "natural": natural, "controls": controls, "special": special,
            "input_counts": input_counts, "trial_counts": trial_counts,
            "audit_counts_not_candidate": audit_counts,
            "audit_branches_not_candidate": audit_branches,
            "candidate_branches": branches,
            "setup_fp_ops": fp_ops(input_counts),
            "per_trial_fp_ops": fp_ops(trial_counts)/256,
            "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            * (1024 if sys.platform.startswith("linux") else 1)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    folder = Path(__file__).parent
    rows = [run_curve(params) for params in CURVES]
    # Ordinary nonspecial branch control: y=0 makes y the local parameter.
    TF = Field(101)
    assert (4*2**3 + 27*98**2) % 101
    assert basis_derivative(TF, 2, (1, 0))[1:] == (0, 1, 0, 1, 0, 1)
    order = 102
    for x in range(101):
        v = (x*x*x + 2*x + 98) % 101
        if v:
            order += 1 if pow(v, 50, 101) == 1 else -1
    assert order == 96 and 102-order == 6
    payload = {"schema": "prime-m6-gram/1",
               "protocol_sha256": hashlib.sha256((folder/"PROTOCOL.md").read_bytes()).hexdigest(),
               "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
               "two_torsion_branch": {"p": 101, "a": 2, "b": 98,
                                      "point": (1, 0), "order": order,
                                      "local_parameter": "y", "derivative": (0, 1, 0, 1, 0, 1)},
               "rows": rows}
    args.output.write_text(json.dumps(payload, sort_keys=True, indent=2) + "\n")
    for row in rows:
        tp = sum(t["truth"] and t["detector"] for t in row["natural"])
        fn = sum(t["truth"] and not t["detector"] for t in row["natural"])
        fp = sum(not t["truth"] and t["detector"] for t in row["natural"])
        print(row["r"], row["support_size"], tp, fn, fp,
              row["per_trial_fp_ops"],
              sum(c["gram_det"] != 0 for c in row["controls"]))


if __name__ == "__main__":
    main()
