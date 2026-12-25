#!/usr/bin/env python3
"""Pinned Otto multi-curve shared-scalar CRT experiment runner (G33-011).

Evaluates 10-bit J=2 pairwise-coprime prime-order curves:
  E_1 / F_1013: y^2 = x^3 + x + 13  (|E_1| = 983 prime)
  E_2 / F_1019: y^2 = x^3 + x + 6   (|E_2| = 1009 prime)
with wrapped shared scalar k in [0, W) where W = 32 * 983 = 31456.

Writes integer metrics JSON to $OTTO_METRICS (and stdout).
"""
from __future__ import annotations

import json
import math
import os
import sys


def splitmix64(state: int) -> tuple[int, int]:
    state = (state + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
    z = state
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    z = (z ^ (z >> 31)) & 0xFFFFFFFFFFFFFFFF
    return state, z


class CurveFp:
    def __init__(self, p: int, a: int, b: int, order: int) -> None:
        self.p = p
        self.a = a % p
        self.b = b % p
        self.order = order

    def add(self, p1: tuple[int, int] | None, p2: tuple[int, int] | None) -> tuple[int, int] | None:
        if p1 is None:
            return p2
        if p2 is None:
            return p1
        x1, y1 = p1
        x2, y2 = p2
        p = self.p
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            lam = ((3 * x1 * x1 + self.a) * pow(2 * y1, -1, p)) % p
        else:
            lam = ((y2 - y1) * pow((x2 - x1) % p, -1, p)) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)

    def neg(self, pt: tuple[int, int] | None) -> tuple[int, int] | None:
        if pt is None:
            return None
        return (pt[0], (-pt[1]) % self.p)

    def sub(self, p1: tuple[int, int] | None, p2: tuple[int, int] | None) -> tuple[int, int] | None:
        return self.add(p1, self.neg(p2))

    def mul(self, k: int, pt: tuple[int, int] | None) -> tuple[int, int] | None:
        if k == 0 or pt is None:
            return None
        if k < 0:
            k = -k
            pt = self.neg(pt)
        acc = None
        base = pt
        while k > 0:
            if k & 1:
                acc = self.add(acc, base)
            base = self.add(base, base)
            k >>= 1
        return acc

    def mul_table(self, pt: tuple[int, int] | None) -> list[tuple[int, int] | None]:
        tbl: list[tuple[int, int] | None] = [None] * self.order
        cur = None
        for i in range(self.order):
            tbl[i] = cur
            cur = self.add(cur, pt)
        return tbl

    def canonical_points(self) -> list[tuple[int, int]]:
        pts = []
        p = self.p
        for x in range(p):
            rhs = (x * x * x + self.a * x + self.b) % p
            if rhs == 0:
                pts.append((x, 0))
            elif pow(rhs, (p - 1) // 2, p) == 1:
                for y in range(1, (p - 1) // 2 + 1):
                    if (y * y) % p == rhs:
                        pts.append((x, y))
                        break
        return pts


def bsgs_bounded(curve: CurveFp, gen: tuple[int, int], target: tuple[int, int] | None, bound: int) -> tuple[int, int]:
    m = int(math.isqrt(max(1, bound))) + 1
    table: dict[tuple[int, int] | None, int] = {}
    cur = None
    ops = 0
    for j in range(m):
        table.setdefault(cur, j)
        cur = curve.add(cur, gen)
        ops += 1
    step = curve.neg(cur)
    gamma = target
    for i in range(m + 1):
        ops += 1
        if gamma in table:
            cand = i * m + table[gamma]
            if cand < bound:
                return cand, ops
        gamma = curve.add(gamma, step)
        ops += 1
    raise RuntimeError("BSGS failed")


def solve_linear_mod_prime(rows: list[tuple[list[int], int]], ncols: int, mod_r: int) -> tuple[list[int] | None, int]:
    m = len(rows)
    if m < ncols:
        return None, 1
    mat = [[(c % mod_r) for c in r] + [rhs % mod_r] for r, rhs in rows]
    ops = 0
    piv_row = 0
    piv_cols = []
    for col in range(ncols):
        if piv_row >= m:
            break
        found = None
        for r in range(piv_row, m):
            ops += 1
            if mat[r][col] != 0:
                found = r
                break
        if found is None:
            continue
        mat[piv_row], mat[found] = mat[found], mat[piv_row]
        inv = pow(mat[piv_row][col], -1, mod_r)
        ops += 2
        for c in range(col, ncols + 1):
            mat[piv_row][c] = (mat[piv_row][c] * inv) % mod_r
        for r in range(m):
            if r != piv_row and mat[r][col] != 0:
                f = mat[r][col]
                ops += 1
                for c in range(col, ncols + 1):
                    mat[r][c] = (mat[r][c] - f * mat[piv_row][c]) % mod_r
        piv_cols.append(col)
        piv_row += 1
    if len(piv_cols) < ncols:
        return None, ops
    return [mat[i][ncols] for i in range(ncols)], ops


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def find_prime_curve(p: int, seen_orders: set[int]) -> tuple[CurveFp, tuple[int, int], list[tuple[int, int]]]:
    for b in range(1, p):
        if (4 + 27 * b * b) % p == 0:
            continue
        tmp = CurveFp(p, 1, b, 0)
        pts = tmp.canonical_points()
        order = 1 + sum(1 if y == 0 else 2 for _, y in pts)
        if is_prime(order) and order not in seen_orders:
            c = CurveFp(p, 1, b, order)
            nz = [pt for pt in pts if pt[1] != 0]
            assert c.mul(order, nz[0]) is None
            return c, nz[0], nz
    raise RuntimeError(f"no prime-order curve over F_{p}")


def build_models() -> list[tuple[CurveFp, tuple[int, int], list[tuple[int, int]], dict[tuple[int, int], tuple[int, int, int, int]]]]:
    seen: set[int] = set()
    raw = []
    for p in (983, 1009):
        c, gen, nz = find_prime_curve(p, seen)
        seen.add(c.order)
        raw.append((c, gen, nz))
    raw.sort(key=lambda t: t[0].order)
    models = []
    fb_sz = 14
    for c, gen, nz in raw:
        fb = nz[:fb_sz]
        lookup: dict[tuple[int, int], tuple[int, int, int, int]] = {}
        for u in range(fb_sz):
            for v in range(u, fb_sz):
                for s1 in (1, -1):
                    for s2 in (1, -1):
                        p1 = fb[u] if s1 == 1 else c.neg(fb[u])
                        p2 = fb[v] if s2 == 1 else c.neg(fb[v])
                        s = c.add(p1, p2)
                        if s is not None:
                            lookup.setdefault(s, (u, s1, v, s2))
        models.append((c, gen, fb, lookup))
    return models


def emit_metrics(payload: dict[str, int]) -> None:
    encoded = json.dumps(payload, sort_keys=True)
    mpath = os.environ.get("OTTO_METRICS")
    if mpath:
        with open(mpath, "w", encoding="utf-8") as fh:
            fh.write(encoded + "\n")
    print(encoded)


def main() -> int:
    arm = sys.argv[1]
    seed = int(os.environ.get("OTTO_SEED", "1"))
    models = build_models()
    r1 = models[0][0].order
    r2 = models[1][0].order
    bound_w = 32 * r1

    st, z = splitmix64(0xC33011000000000 ^ seed)
    true_k = z % bound_w
    targets = [c.mul(true_k, gen) for (c, gen, _, _) in models]

    if arm in ("baseline", "control"):
        k1, ops1 = bsgs_bounded(models[0][0], models[0][1], targets[0], min(bound_w, r1))
        log_steps = r1.bit_length()
        q2_shift = models[1][0].sub(targets[1], models[1][0].mul(k1, models[1][1]))
        g2_step = models[1][0].mul(r1, models[1][1])
        m_bound = (bound_w - k1 + r1 - 1) // r1
        m_val, ops2 = bsgs_bounded(models[1][0], g2_step, q2_shift, max(1, m_bound))
        k_hat = k1 + r1 * m_val
        charged_ops = ops1 + 2 * log_steps + 1 + ops2 + 2
        exact = 1 if (k_hat == true_k and all(models[j][0].mul(k_hat, models[j][1]) == targets[j] for j in range(2))) else 0
        emit_metrics({"charged_ops": charged_ops, "exact_solved": exact})
        return 0

    if arm == "joint_crt":
        fb_len = len(models[0][2])
        g_tbls = [m[0].mul_table(m[1]) for m in models]
        q_tbls = [models[j][0].mul_table(targets[j]) for j in range(2)]
        target_rels = fb_len + 8
        joint_hits = 0
        charged_ops = 0
        curve_rows: list[list[tuple[list[int], int]]] = [[], []]
        while True:
            while joint_hits < target_rels:
                st, za = splitmix64(st)
                st, zb = splitmix64(st)
                a_val = max(1, za % r1)
                b_val = (zb % (r1 - 1)) + 1
                decomps = []
                ok = True
                for j in range(2):
                    c, _, _, lookup = models[j]
                    aj = a_val % c.order
                    bj = b_val % c.order
                    pt = c.add(g_tbls[j][aj], q_tbls[j][bj])
                    charged_ops += 1 + 4  # incremental walk step + m=2 Semaev poly/lookup charge
                    if pt is not None and pt in lookup:
                        decomps.append((*lookup[pt], aj, bj))
                    else:
                        ok = False
                if ok:
                    joint_hits += 1
                    for j in range(2):
                        rj = models[j][0].order
                        u, s1, v, s2, aj, bj = decomps[j]
                        row = [0] * (fb_len + 1)
                        row[u] = (row[u] + s1) % rj
                        row[v] = (row[v] + s2) % rj
                        row[fb_len] = (-bj) % rj
                        curve_rows[j].append((row, aj % rj))
            sol1, la1 = solve_linear_mod_prime(curve_rows[0], fb_len + 1, r1)
            sol2, la2 = solve_linear_mod_prime(curve_rows[1], fb_len + 1, r2)
            charged_ops += la1 + la2
            if sol1 is not None and sol2 is not None:
                k1, k2 = sol1[fb_len], sol2[fb_len]
                inv_r1 = pow(r1, -1, r2)
                k_hat = k1 + r1 * (((k2 - k1) * inv_r1) % r2)
                charged_ops += 2
                if k_hat == true_k and all(models[j][0].mul(k_hat, models[j][1]) == targets[j] for j in range(2)):
                    emit_metrics({"charged_ops": charged_ops, "exact_solved": 1})
                    return 0
            target_rels += 4

    raise SystemExit(f"unknown arm: {arm}")


if __name__ == "__main__":
    raise SystemExit(main())
