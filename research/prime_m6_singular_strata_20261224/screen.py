#!/usr/bin/env python3
"""Toy-only cold screen of repeated-abscissa six-point relations."""
import argparse
import hashlib
import json
import random
from collections import defaultdict

CURVES = ((1019, 6, 19, 1061), (2027, 5, 29, 1951), (5009, 7, 31, 5011))
O = None


class Ops:
    def __init__(self, p):
        self.p = p
        self.c = defaultdict(int)

    def add(self, a, b):
        self.c["A"] += 1
        return (a + b) % self.p

    def sub(self, a, b):
        self.c["A"] += 1
        return (a - b) % self.p

    def mul(self, a, b):
        self.c["M"] += 1
        return a * b % self.p

    def sq(self, a):
        self.c["S"] += 1
        return a * a % self.p

    def power(self, a, e):
        out = 1
        while e:
            if e & 1:
                out = self.mul(out, a)
            e >>= 1
            if e:
                a = self.sq(a)
        return out

    def inv(self, a):
        assert a % self.p
        self.c["I"] += 1
        return self.power(a, self.p - 2)

    def point_add(self, P, Q, a):
        if P is O:
            return Q
        if Q is O:
            return P
        x, y = P
        u, v = Q
        if x == u:
            if self.add(y, v) == 0:
                return O
            slope = self.mul(self.add(self.mul(3, self.sq(x)), a),
                             self.inv(self.mul(2, y)))
        else:
            slope = self.mul(self.sub(v, y), self.inv(self.sub(u, x)))
        z = self.sub(self.sub(self.sq(slope), x), u)
        return z, self.sub(self.mul(slope, self.sub(x, z)), y)

    def scalar(self, P, n, a):
        out = O
        while n:
            if n & 1:
                out = self.point_add(out, P, a)
            n >>= 1
            if n:
                P = self.point_add(P, P, a)
        return out

    def price(self):
        return self.c["A"] + self.c["M"] + self.c["S"]


def roots_and_points(op, a, b):
    p = op.p
    roots = {}
    for y in range(p):
        roots.setdefault(op.sq(y), y)
    pts = []
    for x in range(p):
        rhs = op.add(op.add(op.mul(op.sq(x), x), op.mul(a, x)), b)
        if rhs in roots:
            y = roots[rhs]
            pts.append((x, y))
            if y:
                pts.append((x, p - y))
    return roots, pts


def base(op, a, b, roots, n):
    out = []
    rejected = 0
    for x in range(op.p):
        rhs = op.add(op.add(op.mul(op.sq(x), x), op.mul(a, x)), b)
        y = roots.get(rhs)
        if y is None:
            rejected += 1
            continue
        out.append((x, min(y, op.p - y)))
        if len(out) == n:
            break
    assert len(out) == n and len(set(out)) == n
    return out, rejected


def child_seed(master, label):
    payload = f"prime-m6-diagonal-v1|{master}|{label}".encode()
    return int.from_bytes(hashlib.sha256(payload).digest(), "big")


def rho(op, G, Q, a, r, seed):
    rng = random.Random(seed)
    jumps = []
    for _ in range(16):
        u, v = rng.randrange(r), rng.randrange(r)
        jumps.append((op.point_add(op.scalar(G, u, a), op.scalar(Q, v, a), a), u, v))

    def canonical(state):
        P, u, v = state
        if P is not O and P[1] > op.p - P[1]:
            return (P[0], op.sub(0, P[1])), -u % r, -v % r
        return state

    def step(state):
        P, u, v = state
        bucket = 0 if P is O else (P[0] + 3 * P[1]) % len(jumps)
        J, ju, jv = jumps[bucket]
        return canonical((op.point_add(P, J, a), (u + ju) % r, (v + jv) % r))

    for _ in range(30):
        u, v = rng.randrange(r), rng.randrange(r)
        start = canonical((op.point_add(op.scalar(G, u, a), op.scalar(Q, v, a), a), u, v))
        slow, fast = step(start), step(step(start))
        while slow[0] != fast[0]:
            slow, fast = step(slow), step(step(fast))
        den = (fast[2] - slow[2]) % r
        if den:
            k = (slow[1] - fast[1]) * pow(den, -1, r) % r
            if op.scalar(G, k, a) == Q:
                return k
    raise RuntimeError("rho restart cap")


def rho_plain(op, G, Q, a, r, seed):
    rng = random.Random(seed)

    def step(state):
        P, u, v = state
        bucket = 0 if P is O else P[0] % 3
        if bucket == 0:
            return op.point_add(P, G, a), (u + 1) % r, v
        if bucket == 1:
            return op.point_add(P, Q, a), u, (v + 1) % r
        return op.point_add(P, P, a), 2 * u % r, 2 * v % r

    for _ in range(30):
        u, v = rng.randrange(r), rng.randrange(r)
        start = (op.point_add(op.scalar(G, u, a), op.scalar(Q, v, a), a), u, v)
        slow, fast = step(start), step(step(start))
        while slow[0] != fast[0]:
            slow, fast = step(slow), step(step(fast))
        den = (fast[2] - slow[2]) % r
        if den:
            k = (slow[1] - fast[1]) * pow(den, -1, r) % r
            if op.scalar(G, k, a) == Q:
                return k
    raise RuntimeError("plain rho restart cap")


def rho_with_fresh_walks(fn, op, G, Q, a, r, seed):
    """Charge all failed walks and retry with independent deterministic tables."""
    for attempt in range(32):
        try:
            return fn(op, G, Q, a, r, seed + attempt)
        except RuntimeError as exc:
            if "restart cap" not in str(exc):
                raise
    raise RuntimeError("32 fresh-walk rho attempts exhausted")


def run(seed, trials):
    rows = []
    for p, a, b, r in CURVES:
        root_op = Ops(p)
        roots, points = roots_and_points(root_op, a, b)
        assert (4 * a**3 + 27 * b**2) % p != 0
        assert len(points) + 1 == r and r != p and r != p + 1
        G = points[0]
        sizes = sorted({max(2, round(r ** (1 / 6))),
                        max(2, round(r ** (1 / 3)))})
        arms = []
        for n in sizes:
            for arm in ("direct", "diagonal"):
                op = Ops(p)
                B, rejected = base(op, a, b, roots, n)
                doubles = ([op.point_add(P, P, a) for P in B]
                           if arm == "diagonal" else [])
                arms.append((n, arm, op, B, rejected, doubles))
        excluded = set(arms[-1][3])
        target_pool = [P for P in points if P not in excluded]
        Q = random.Random(child_seed(seed, f"target:{p}")).choice(target_pool)
        for n, arm, op, B, rejected, doubles in arms:
            rng = random.Random(child_seed(seed, f"tuple:{p}:{n}:{arm}"))
            # Candidate trials see only the public target coordinates and base.
            setup = op.price() + root_op.price()
            trial_start = op.price()
            trial_start_counts = dict(op.c)
            hits = 0
            first_coeff_ids = None
            for j in range(trials):
                if arm == "diagonal":
                    ids = [rng.randrange(n) for _ in range(5)]
                    points_to_add = [doubles[ids[0]]] + [B[i] for i in ids[1:]]
                    coeff_ids = [ids[0]] + ids
                else:
                    ids = [rng.randrange(n) for _ in range(6)]
                    points_to_add = [B[i] for i in ids]
                    coeff_ids = ids
                R = O
                for item in points_to_add:
                    R = op.point_add(R, item, a)
                if R == Q:
                    hits += 1
                    if first_coeff_ids is None:
                        first_coeff_ids = coeff_ids
            trial_end = op.price()
            trial_end_counts = dict(op.c)
            # Output root is frozen before building a toy log table or rho walk.
            table = {}
            P = O
            for k in range(r):
                table[P] = k
                P = op.point_add(P, G, a)
            assert len(table) == r
            logs = [table[P] for P in B]
            solved = (sum(logs[i] for i in first_coeff_ids) % r
                      if first_coeff_ids is not None else None)
            rho_seed = child_seed(seed, f"rho:{p}")
            rho_op = Ops(p)
            rho_k = rho_with_fresh_walks(rho, rho_op, G, Q, a, r, rho_seed)
            plain_op = Ops(p)
            assert rho_with_fresh_walks(rho_plain, plain_op, G, Q, a, r,
                                        rho_seed) == rho_k
            best_rho_cost = min(rho_op.price(), plain_op.price())
            decomposed = solved is not None
            if decomposed:
                assert solved == rho_k
            final_log = solved if decomposed else rho_k
            before_verification = op.price()
            assert op.scalar(G, final_log, a) == Q
            verification_cost = op.price() - before_verification
            # Every held-out log is recovered cold by the matched rho control.
            # Candidate failure is preserved, not converted into a hit.
            per_trial = (trial_end - trial_start) / trials
            per_trial_counts = {key: (trial_end_counts.get(key, 0)
                                      - trial_start_counts.get(key, 0))
                                / trials for key in ("M", "S", "A", "I")}
            # For Q uniform outside {O} and all three bases, each fixed tuple
            # hits with probability either zero or 1/len(target_pool).
            p_rel_bound = 1 / len(target_pool)
            rows.append(dict(p=p, a=a, b=b, r=r, arm=arm, n=n, rejected=rejected,
                             target=list(Q), trials=trials, hits=hits,
                             decomposed=decomposed,
                             p_rel_empirical=hits / trials,
                             p_rel_upper_bound_out_of_base=p_rel_bound,
                             target_coverage_upper_bound=min(1, n**5 / len(target_pool))
                             if arm == "diagonal" else min(1, n**6 / len(target_pool)),
                             per_trial_fp_ops=per_trial, per_trial_counts=per_trial_counts,
                             projected_n_relations=n,
                             projected_collection_fp_ops_lower_bound=per_trial
                             * len(target_pool) * n,
                             target_pool_size=len(target_pool),
                             rho_fp_ops=best_rho_cost,
                             rho_negation_fp_ops=rho_op.price(),
                             rho_plain_fp_ops=plain_op.price(), cold_setup_fp_ops=setup,
                             cold_screen_fp_ops=op.price() + root_op.price(),
                             cold_total_with_fallback_fp_ops=op.price() + root_op.price()
                             + (0 if decomposed else best_rho_cost),
                             verification_fp_ops=verification_cost,
                             candidate_log=solved, rho_log=rho_k,
                             final_log=final_log, used_rho_fallback=not decomposed,
                             peak_points_cold_table=r + len(points) + n + len(doubles),
                             peak_field_entries_root_table=p))
    return rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=20261224)
    ap.add_argument("--trials", type=int, default=10000)
    args = ap.parse_args()
    print(json.dumps(dict(schema="prime-m6-diagonal/v1", seed=args.seed,
                          rows=run(args.seed, args.trials)), indent=2))
