#!/usr/bin/env python3
"""Pinned Otto instrument: counted-FPM Pure-IC comparison on E(F_271) (3 | t_E).

Compares universal degree-3 Chebyshev-Kuhn genus-2 coset-chain Cantor Pure-IC
(`treatment`) against matched-|B| native genus-1 Semaev S_3 Pure-IC (`baseline`
and disjoint-seed `control`) with exact 2-core col_G-pivot RREF over Z/nZ.
"""
from __future__ import annotations

import json
import math
import os
import sys


class Ops:
    def __init__(self) -> None:
        self.fmul = 0
        self.fsqr = 0
        self.finv = 0

    def fpm(self) -> int:
        return self.fmul + self.fsqr + 10 * self.finv


P = 271  # 271 == 1 mod 3, 271 == 3 mod 4


def inv_p(a: int, ops: Ops, mod: int = P) -> int:
    a %= mod
    assert a != 0
    ops.finv += 1
    return pow(a, -1, mod)


def mul_p(a: int, b: int, ops: Ops, mod: int = P) -> int:
    ops.fmul += 1
    return (a * b) % mod


def sqr_p(a: int, ops: Ops, mod: int = P) -> int:
    ops.fsqr += 1
    return (a * a) % mod


def sqrt_p(a: int, ops: Ops) -> int | None:
    a %= P
    if a == 0:
        return 0
    # P == 3 mod 4: (P + 1) // 4 == 68
    ops.fmul += 9
    r = pow(a, (P + 1) // 4, P)
    if sqr_p(r, ops) == a:
        return r
    return None


def is_prime(n: int) -> bool:
    if n < 2 or n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def find_curve_271():
    a = P - 3
    for b in range(1, P):
        if b in (2, P - 2):
            continue
        cnt = 1
        gen = None
        for x in range(P):
            rhs = (x * x * x + a * x + b) % P
            if rhs == 0:
                cnt += 1
            elif pow(rhs, (P - 1) // 2, P) == 1:
                cnt += 2
                if gen is None:
                    gen = (x, pow(rhs, (P + 1) // 4, P))
        tr = P + 1 - cnt
        if tr % 3 == 0 and is_prime(cnt) and cnt != P and gen is not None:
            return a, b, cnt, gen
    raise RuntimeError("no curve")


def ec_add(p1, p2, a: int, ops: Ops):
    if p1 is None:
        return p2
    if p2 is None:
        return p1
    x1, y1 = p1
    x2, y2 = p2
    if x1 == x2:
        if (y1 + y2) % P == 0:
            return None
        lam = mul_p((3 * sqr_p(x1, ops) + a) % P, inv_p((2 * y1) % P, ops), ops)
    else:
        lam = mul_p((y2 - y1) % P, inv_p((x2 - x1) % P, ops), ops)
    x3 = (sqr_p(lam, ops) - x1 - x2) % P
    y3 = (mul_p(lam, (x1 - x3) % P, ops) - y1) % P
    return (x3, y3)


def ec_mul(k: int, pt, a: int, ops: Ops):
    acc = None
    cur = pt
    while k > 0:
        if k & 1:
            acc = ec_add(acc, cur, a, ops)
        k >>= 1
        if k:
            cur = ec_add(cur, cur, a, ops)
    return acc


def rref_homog(rows: list[list[int]], ncols: int, col_g: int, n: int, ops: Ops):
    col_q = ncols - 1
    mat = [r[:] for r in rows]
    r_idx = 0
    pivs: list[int] = []
    for c in range(ncols):
        piv = None
        for i in range(r_idx, len(mat)):
            if mat[i][c] % n != 0:
                piv = i
                break
        if piv is None:
            continue
        mat[r_idx], mat[piv] = mat[piv], mat[r_idx]
        inv = inv_p(mat[r_idx][c], ops, n)
        for j in range(c, ncols):
            mat[r_idx][j] = mul_p(mat[r_idx][j], inv, ops, n)
        prow = mat[r_idx][:]
        for i in range(len(mat)):
            if i != r_idx and mat[i][c] != 0:
                fac = mat[i][c]
                for j in range(c, ncols):
                    mat[i][j] = (mat[i][j] - mul_p(fac, prow[j], ops, n)) % n
        pivs.append(c)
        r_idx += 1
    assert col_q not in pivs
    if col_g not in pivs:
        return None
    rg = pivs.index(col_g)
    cq = mat[rg][col_q] % n
    if cq == 0:
        return None
    return (-inv_p(cq, ops, n)) % n


def p_trim(p: list[int]) -> list[int]:
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def p_add(a: list[int], b: list[int]) -> list[int]:
    m = max(len(a), len(b))
    return p_trim([((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % P for i in range(m)])


def p_sub(a: list[int], b: list[int]) -> list[int]:
    m = max(len(a), len(b))
    return p_trim([((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % P for i in range(m)])


def p_mul(a: list[int], b: list[int], ops: Ops) -> list[int]:
    out = [0] * (len(a) + len(b) - 1)
    for i, av in enumerate(a):
        for j, bv in enumerate(b):
            out[i + j] = (out[i + j] + mul_p(av, bv, ops)) % P
    return p_trim(out)


def p_divmod(a: list[int], b: list[int], ops: Ops) -> tuple[list[int], list[int]]:
    rem = p_trim(a[:])
    div = p_trim(b[:])
    if len(rem) < len(div):
        return [0], rem
    inv_lc = 1 if div[-1] == 1 else inv_p(div[-1], ops)
    quo = [0] * (len(rem) - len(div) + 1)
    while len(rem) >= len(div) and not (len(rem) == 1 and rem[0] == 0):
        sh = len(rem) - len(div)
        fac = rem[-1] if inv_lc == 1 else mul_p(rem[-1], inv_lc, ops)
        quo[sh] = fac
        for i, dv in enumerate(div):
            rem[sh + i] = (rem[sh + i] - mul_p(fac, dv, ops)) % P
        rem = p_trim(rem)
    return p_trim(quo), rem


def p_monic(a: list[int], ops: Ops) -> list[int]:
    a = p_trim(a[:])
    if a[-1] in (0, 1):
        return a
    inv = inv_p(a[-1], ops)
    return [mul_p(c, inv, ops) for c in a[:-1]] + [1]


def p_xgcd(a: list[int], b: list[int], ops: Ops):
    old_r, r = p_trim(a[:]), p_trim(b[:])
    old_s, s = [1], [0]
    old_t, t = [0], [1]
    while not (len(r) == 1 and r[0] == 0):
        q, rem = p_divmod(old_r, r, ops)
        old_r, r = r, rem
        old_s, s = s, p_sub(old_s, p_mul(q, s, ops))
        old_t, t = t, p_sub(old_t, p_mul(q, t, ops))
    if old_r[-1] != 1:
        inv = inv_p(old_r[-1], ops)
        old_r = [mul_p(c, inv, ops) for c in old_r]
        old_s = p_trim([mul_p(c, inv, ops) for c in old_s])
        old_t = p_trim([mul_p(c, inv, ops) for c in old_t])
    return old_r, old_s, old_t


def cantor_red(u: list[int], v: list[int], f5: list[int], ops: Ops):
    while len(u) - 1 > 2:
        num = p_sub(f5, p_mul(v, v, ops))
        if num == [0]:
            return ([1], [0])
        ur, _ = p_divmod(num, u, ops)
        u = p_monic(ur, ops)
        _, v = p_divmod([(-c) % P for c in v], u, ops)
    _, v = p_divmod(v, u, ops)
    return (u, v)


def cantor_add(d1, d2, f5: list[int], ops: Ops):
    g1, e1, e2 = p_xgcd(d1[0], d2[0], ops)
    if g1 == [1]:
        _, tmp = p_divmod(p_mul(e1, p_sub(d2[1], d1[1]), ops), d2[0], ops)
        vo = p_add(d1[1], p_mul(d1[0], tmp, ops))
        uo = p_mul(d1[0], d2[0], ops)
    else:
        d, c1, c2 = p_xgcd(g1, p_add(d1[1], d2[1]), ops)
        s1 = p_mul(c1, e1, ops)
        s2 = p_mul(c1, e2, ops)
        u1d, _ = p_divmod(d1[0], d, ops)
        u2d, _ = p_divmod(d2[0], d, ops)
        uo = p_monic(p_mul(u1d, u2d, ops), ops)
        t1 = p_mul(p_mul(s1, d1[0], ops), d2[1], ops)
        t2 = p_mul(p_mul(s2, d2[0], ops), d1[1], ops)
        t3 = p_mul(c2, p_add(p_mul(d1[1], d2[1], ops), f5), ops)
        nv, _ = p_divmod(p_add(p_add(t1, t2), t3), d, ops)
        _, vo = p_divmod(nv, uo, ops)
    return cantor_red(uo, vo, f5, ops)


def run_s3(a: int, b: int, n: int, gen, q_pt, fb_size: int) -> tuple[int, int, int]:
    ops = Ops()
    fb = []
    xmap = {}
    for x in range(P):
        rhs = (mul_p(sqr_p(x, ops), x, ops) + mul_p(a, x, ops) + b) % P
        y = sqrt_p(rhs, ops)
        if y:
            idx = len(fb)
            fb.append((x, y))
            xmap[x] = (idx, y)
            if len(fb) == fb_size:
                break
    ncols = fb_size + 2
    col_g, col_q = fb_size, fb_size + 1
    rows = []
    trials = 0
    ua, va, pa = 1, 0, gen
    ub, vb, pb = 0, 1, q_pt
    step = 0
    while True:
        step += 1
        if step & 1:
            pa = ec_add(pa, gen, a, ops)
            ua = (ua + 1) % n
            us, vs, rc = ua, va, pa
        else:
            pb = ec_add(pb, pa, a, ops)
            ub = (ub + ua) % n
            vb = (vb + va) % n
            us, vs, rc = ub, vb, pb
        if rc is None:
            continue
        xr, yr = rc
        for idx1, (x1, y1) in enumerate(fb):
            if x1 == xr:
                continue
            inv_dx = inv_p((x1 - xr) % P, ops)
            for sgn1 in (1, -1):
                trials += 1
                y1s = y1 if sgn1 == 1 else (P - y1) % P
                lam = mul_p((y1s - yr) % P, inv_dx, ops)
                x2 = (sqr_p(lam, ops) - xr - x1) % P
                if x2 in xmap:
                    idx2, y2c = xmap[x2]
                    y2s = (mul_p(lam, (xr - x2) % P, ops) - yr) % P
                    sgn2 = 1 if y2s == y2c else -1
                    row = [0] * ncols
                    row[col_g] = us % n
                    row[col_q] = vs % n
                    row[idx1] = (row[idx1] + sgn1) % n
                    row[idx2] = (row[idx2] - sgn2) % n
                    rows.append(row)
                    if len(rows) >= ncols - 1:
                        ans = rref_homog(rows, ncols, col_g, n, ops)
                        if ans is not None:
                            return ops.fpm(), trials, ans


def run_kuhn(a: int, b: int, n: int, gen, q_pt, fb_size: int) -> tuple[int, int, int]:
    ops = Ops()
    f5 = [(-324 * a * b) % P, (108 * a * a) % P, (-27 * b) % P, (21 * a) % P, 0, 1]
    w0 = ([(12 * a) % P, 0, 1], [0])
    c_pts = []
    for u in range(P):
        u2p = (sqr_p(u, ops) + 12 * a) % P
        if u2p == 0:
            continue
        u3 = mul_p(sqr_p(u, ops), u, ops)
        rhs = mul_p(u2p, (u3 + 9 * a * u - 27 * b) % P, ops)
        v = sqrt_p(rhs, ops)
        if v:
            c_pts.append((u, v))
            if len(c_pts) == fb_size:
                break

    def pullback(pt):
        x0, y0 = pt
        u3p = [(-108 * (a * x0 + b)) % P, 0, (-9 * x0) % P, 1]
        den = [(216 * b) % P, (36 * a) % P, 0, 1]
        g, inv_d, _ = p_xgcd(den, u3p, ops)
        assert g == [1]
        u2sq = p_mul(w0[0], w0[0], ops)
        num = p_mul(u2sq, [(27 * y0) % P], ops)
        _, v3p = p_divmod(p_mul(num, inv_d, ops), u3p, ops)
        return cantor_add(cantor_red(u3p, v3p, f5, ops), w0, f5, ops)

    dg = pullback(gen)
    dq = pullback(q_pt)
    pair_map = {}
    for i in range(fb_size):
        for j in range(i + 1, fb_size):
            pair_map[((-(c_pts[i][0] + c_pts[j][0])) % P, mul_p(c_pts[i][0], c_pts[j][0], ops))] = (i, j)
    base_1pt = [([(-ub) % P, 1], [vb]) for ub, vb in c_pts]
    offsets = []
    cur_d = ([1], [0])
    cur_c = [0] * fb_size
    k = 0
    while len(offsets) < 128:
        idx = (k * 5 + 1) % fb_size
        k += 1
        cur_d = cantor_add(cur_d, base_1pt[idx], f5, ops)
        cur_c[idx] = (cur_c[idx] + 1) % n
        if len(cur_d[0]) == 3:
            offsets.append((cur_c[:], cur_d))

    ncols = fb_size + 2
    col_g, col_q = fb_size, fb_size + 1
    rows = []
    trials = 0
    ua, va, da = 1, 0, dg
    ub, vb, db = 0, 1, dq
    step = 0
    while True:
        step += 1
        if step & 1:
            da = cantor_add(da, dg, f5, ops)
            ua = (ua + 1) % n
            us, vs, d_base = ua, va, da
        else:
            db = cantor_add(db, da, f5, ops)
            ub = (ub + ua) % n
            vb = (vb + va) % n
            us, vs, d_base = ub, vb, db
        for off_c, d_off in offsets:
            trials += 1
            dc = cantor_add(d_base, d_off, f5, ops)
            if len(dc[0]) == 3:
                key = (dc[0][1], dc[0][0])
                if key in pair_map:
                    i1, i2 = pair_map[key]
                    v0 = dc[1][0]
                    v1 = dc[1][1] if len(dc[1]) > 1 else 0
                    vr1 = (v0 + mul_p(v1, c_pts[i1][0], ops)) % P
                    vr2 = (v0 + mul_p(v1, c_pts[i2][0], ops)) % P
                    s1 = 1 if vr1 == c_pts[i1][1] else -1
                    s2 = 1 if vr2 == c_pts[i2][1] else -1
                    row = off_c[:] + [us % n, vs % n]
                    row[i1] = (row[i1] - s1) % n
                    row[i2] = (row[i2] - s2) % n
                    rows.append(row)
                    if len(rows) >= ncols - 1:
                        ans = rref_homog(rows, ncols, col_g, n, ops)
                        if ans is not None:
                            return ops.fpm(), trials, ans


def main() -> None:
    mode = sys.argv[1] if len(sys.argv) > 1 else "s3"
    seed = int(os.environ["OTTO_SEED"])
    metrics_out = os.environ["OTTO_METRICS"]
    a, b, n, gen = find_curve_271()
    fb_size = max(6, int(0.43 * math.isqrt(n)))
    secret = ((seed * 97 + 31) % (n - 3)) + 2
    dummy = Ops()
    q_pt = ec_mul(secret, gen, a, dummy)
    if mode == "kuhn":
        fpm, trials, rec = run_kuhn(a, b, n, gen, q_pt, fb_size)
    else:
        fpm, trials, rec = run_s3(a, b, n, gen, q_pt, fb_size)
    assert rec == secret, f"mismatch {rec} != {secret}"
    with open(metrics_out, "w", encoding="utf-8") as fh:
        json.dump({"fpm": fpm, "trials": trials, "verified": 1}, fh)
    print(f"mode={mode} seed={seed} fpm={fpm} trials={trials} rec={rec}")


if __name__ == "__main__":
    main()
