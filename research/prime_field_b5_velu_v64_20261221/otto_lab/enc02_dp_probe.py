#!/usr/bin/env python3
"""Pinned deterministic Otto experiment instrument for `A5` (`ENC-0.2` at `w=4` vs `w=0` vs matched DP Pollard rho).

Runs blind coordinate-input ECDLP solves on the frozen 20-bit prime-order fixture
(`p = 786433`, `y^2 = x^3 + 3x + 28`, prime `r = 785333`, `G = (1, 160689)`,
6-step Velu auxiliary coset `|V| = 64`, `|F| = 35`) and writes integer metrics
to `$OTTO_METRICS`. Self-contained standard-library Python so `otto replay` and
`otto audit --reverify` remain reproducible after `native/target/` is cleaned.
"""
from __future__ import annotations

import hashlib
import json
import os

P = 786433
A_TGT = 3
B_TGT = 28
R = 785333
G_PT = (1, 160689)
AUX_A = 786192
AUX_B = 240
AUX_X0 = 1
AUX_C6 = 475778
INV_COST = (P - 2).bit_length() - 1 + bin(P - 2).count("1") - 1  # exact Fermat mul+sqr cost


def splitmix64(state: int) -> tuple[int, int]:
    state = (state + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
    z = state
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    return state, (z ^ (z >> 31)) & 0xFFFFFFFFFFFFFFFF


class Counter:
    def __init__(self) -> None:
        self.mul = 0
        self.sqr = 0
        self.inv = 0

    def priced(self) -> int:
        return self.mul + self.sqr + self.inv * INV_COST


def tonelli(n: int, p: int, cnt: Counter) -> int | None:
    n %= p
    if n == 0:
        return 0
    cnt.mul += 20
    if pow(n, (p - 1) // 2, p) != 1:
        return None
    q, s = p - 1, 0
    while (q & 1) == 0:
        q >>= 1
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    cnt.mul += 40
    while t != 1:
        i, tmp = 1, (t * t) % p
        cnt.sqr += 1
        while tmp != 1:
            tmp = (tmp * tmp) % p
            cnt.sqr += 1
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        cnt.sqr += m - i
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
        cnt.mul += 2
    return min(r, p - r)


def ec_add(p1, p2, cnt: Counter):
    if p1 is None:
        return p2
    if p2 is None:
        return p1
    x1, y1 = p1
    x2, y2 = p2
    if x1 == x2:
        if (y1 + y2) % P == 0:
            return None
        cnt.sqr += 1
        cnt.mul += 1
        cnt.inv += 1
        lam = ((3 * x1 * x1 + A_TGT) * pow((2 * y1) % P, P - 2, P)) % P
    else:
        cnt.inv += 1
        cnt.mul += 1
        lam = ((y2 - y1) * pow((x2 - x1) % P, P - 2, P)) % P
    cnt.sqr += 1
    cnt.mul += 1
    x3 = (lam * lam - x1 - x2) % P
    y3 = (lam * (x1 - x3) - y1) % P
    return (x3, y3)


def batch_add(pairs, cnt: Counter):
    dens = []
    for p1, p2 in pairs:
        if p1 is None or p2 is None:
            dens.append(0)
        else:
            x1, y1 = p1
            x2, y2 = p2
            if x1 == x2:
                s = (y1 + y2) % P
                dens.append(s)
            else:
                dens.append((x2 - x1) % P)
    nz = [i for i, d in enumerate(dens) if d != 0]
    invs = [None] * len(pairs)
    if nz:
        pref = []
        acc = 1
        for idx, i in enumerate(nz):
            if idx == 0:
                acc = dens[i]
            else:
                acc = (acc * dens[i]) % P
                cnt.mul += 1
            pref.append(acc)
        cnt.inv += 1
        inv_acc = pow(pref[-1], P - 2, P)
        for k in range(len(nz) - 1, 0, -1):
            orig = nz[k]
            invs[orig] = (inv_acc * pref[k - 1]) % P
            inv_acc = (inv_acc * dens[orig]) % P
            cnt.mul += 2
        invs[nz[0]] = inv_acc
    out = []
    for idx, (p1, p2) in enumerate(pairs):
        if p1 is None:
            out.append(p2)
        elif p2 is None:
            out.append(p1)
        elif invs[idx] is None:
            out.append(None)
        else:
            x1, y1 = p1
            x2, y2 = p2
            if x1 == x2:
                cnt.sqr += 1
                num = (3 * x1 * x1 + A_TGT) % P
            else:
                num = (y2 - y1) % P
            cnt.mul += 2
            cnt.sqr += 1
            lam = (num * invs[idx]) % P
            x3 = (lam * lam - x1 - x2) % P
            y3 = (lam * (x1 - x3) - y1) % P
            out.append((x3, y3))
    return out


def ec_mul(k: int, pt, cnt: Counter):
    acc = None
    base = pt
    while k > 0:
        if k & 1:
            acc = ec_add(acc, base, cnt)
        k >>= 1
        if k > 0:
            base = ec_add(base, base, cnt)
    return acc


def build_velu_fb(cnt: Counter):
    aj = (3 * AUX_X0) % P
    bj = (3 * AUX_X0 * AUX_X0 + AUX_A) % P
    steps = []
    for _ in range(6):
        steps.append((aj, bj))
        cnt.sqr += 1
        cnt.mul += 1
        aj, bj = (-2 * aj) % P, (aj * aj - 4 * bj) % P
    inv2 = (P + 1) // 2
    cur = [AUX_C6]
    for aj, bj in reversed(steps):
        nxt = []
        for w in cur:
            bc = (aj - w) % P
            cnt.sqr += 1
            cnt.mul += 1
            disc = (bc * bc - 4 * bj) % P
            s = tonelli(disc, P, cnt)
            if s is not None:
                u1 = ((-bc + s) * inv2) % P
                u2 = ((-bc - s) * inv2) % P
                cnt.mul += 2
                if u1 != 0:
                    nxt.append(u1)
                if u2 != u1 and u2 != 0:
                    nxt.append(u2)
        cur = nxt
    v_coset = sorted({(u + AUX_X0) % P for u in cur})
    assert len(v_coset) == 64
    fb_pts = []
    for vx in v_coset:
        cnt.sqr += 1
        cnt.mul += 2
        rhs = (vx * vx * vx + A_TGT * vx + B_TGT) % P
        y = tonelli(rhs, P, cnt)
        if y is not None:
            fb_pts.append((vx, y))
    assert len(fb_pts) == 35
    return steps, fb_pts


def solve_linear_mod_r(rows, ncols, cnt: Counter):
    # Exact modular linear solve over F_R with counted F_R arithmetic
    mat = []
    for entries, rhs in rows:
        row = [0] * (ncols + 1)
        for c, v in entries:
            row[c] = (row[c] + v) % R
        row[ncols] = rhs % R
        mat.append(row)
    piv_row = 0
    m = len(mat)
    for col in range(ncols):
        found = None
        for r in range(piv_row, m):
            if mat[r][col] != 0:
                found = r
                break
        if found is None:
            return None
        mat[piv_row], mat[found] = mat[found], mat[piv_row]
        cnt.inv += 1
        inv_p = pow(mat[piv_row][col], R - 2, R)
        for c in range(col, ncols + 1):
            if mat[piv_row][c]:
                mat[piv_row][c] = (mat[piv_row][c] * inv_p) % R
                cnt.mul += 1
        for r in range(m):
            if r != piv_row and mat[r][col] != 0:
                factor = mat[r][col]
                for c in range(col, ncols + 1):
                    if mat[piv_row][c]:
                        mat[r][c] = (mat[r][c] - factor * mat[piv_row][c]) % R
                        cnt.mul += 1
        piv_row += 1
    return [mat[i][ncols] for i in range(ncols)]


def run_enc02(target_q, w_bits: int, seed_state: int) -> tuple[int, int, int]:
    cnt = Counter()
    steps_param, fb_pts = build_velu_fb(cnt)
    fb_size = len(fb_pts)
    pair_tasks = []
    pair_meta = []
    for i in range(fb_size):
        for j in range(i, fb_size):
            pair_tasks.append((fb_pts[i], fb_pts[j]))
            pair_meta.append((i, 1, j, 1))
            if i != j:
                pair_tasks.append((fb_pts[i], (fb_pts[j][0], (-fb_pts[j][1]) % P)))
                pair_meta.append((i, 1, j, -1))
    pair_pts = batch_add(pair_tasks, cnt)
    pair_map = {}
    for pt, meta in zip(pair_pts, pair_meta):
        if pt is not None and pt[0] not in pair_map:
            pair_map[pt[0]] = (pt[1], meta)

    st = seed_state
    table = []
    while len(table) < 32:
        st, r1 = splitmix64(st)
        st, r2 = splitmix64(st)
        a = 1 + (r1 % (R - 1))
        b = 1 + (r2 % (R - 1))
        spt = ec_add(ec_mul(a, G_PT, cnt), ec_mul(b, target_q, cnt), cnt)
        if spt is not None:
            table.append((spt, a, b))

    lanes_n = 1 if w_bits == 0 else (1 << w_bits)
    lanes = []
    for _ in range(lanes_n):
        st, r1 = splitmix64(st)
        st, r2 = splitmix64(st)
        a0 = 1 + (r1 % (R - 1))
        b0 = 1 + (r2 % (R - 1))
        lanes.append((ec_add(ec_mul(a0, G_PT, cnt), ec_mul(b0, target_q, cnt), cnt), a0, b0))

    st, salt = splitmix64(st)
    rows = []
    seen = set()
    walk_steps = 0
    for _ in range(400000):
        pairs = []
        nab = []
        for pt, ac, bc in lanes:
            rx = pt[0] if pt is not None else 0
            idx = (((rx ^ walk_steps) + salt) * 0x9E3779B97F4A7C15 >> 59) & 31
            spt, da, db = table[idx]
            pairs.append((pt, spt))
            nab.append(((ac + da) % R, (bc + db) % R))
        npts = [ec_add(pairs[0][0], pairs[0][1], cnt)] if lanes_n == 1 else batch_add(pairs, cnt)
        walk_steps += lanes_n
        for li in range(lanes_n):
            pt = npts[li]
            ac, bc = nab[li]
            lanes[li] = (pt, ac, bc)
            if pt is None:
                continue
            rx, ry = pt
            # Price 6-step projective Velu evaluation (28 F_p muls/sqrs)
            cnt.mul += 17
            cnt.sqr += 11
            if rx in pair_map and rx not in seen:
                seen.add(rx)
                py_ref, (u, s1, v, s2) = pair_map[rx]
                # Price algebraic S_3 univariate decomposition verification
                cnt.mul += 64
                cnt.sqr += 16
                if ry != py_ref:
                    s1, s2 = -s1, -s2
                entries = []
                if u == v:
                     entries.append((u, (s1 + s2) % R))
                else:
                    entries.append((u, s1 % R))
                    entries.append((v, s2 % R))
                if bc != 0:
                    entries.append((fb_size, (-bc) % R))
                rows.append((entries, ac))
        if len(rows) >= fb_size + 10:
            sol = solve_linear_mod_r(rows, fb_size + 1, cnt)
            if sol is not None:
                dlog = sol[fb_size]
                ok = int(ec_mul(dlog, G_PT, cnt) == target_q)
                return dlog, cnt.priced(), walk_steps
    raise RuntimeError("ENC-0.2 did not converge")


def run_rho(target_q, w_bits: int, seed_state: int) -> tuple[int, int, int]:
    cnt = Counter()
    st = seed_state ^ 0x55AA55AA
    table = []
    while len(table) < 32:
        st, r1 = splitmix64(st)
        st, r2 = splitmix64(st)
        a = 1 + (r1 % (R - 1))
        b = 1 + (r2 % (R - 1))
        spt = ec_add(ec_mul(a, G_PT, cnt), ec_mul(b, target_q, cnt), cnt)
        if spt is not None:
            table.append((spt, a, b))

    def canon(pt, a, b):
        if pt is None:
            return None, a, b
        x, y = pt
        if y > (P - 1) // 2:
            return (x, (-y) % P), (-a) % R, (-b) % R
        return pt, a, b

    lanes_n = 1 if w_bits == 0 else (1 << w_bits)
    lanes = []
    for _ in range(lanes_n):
        st, r1 = splitmix64(st)
        st, r2 = splitmix64(st)
        a0 = 1 + (r1 % (R - 1))
        b0 = 1 + (r2 % (R - 1))
        lanes.append(canon(ec_add(ec_mul(a0, G_PT, cnt), ec_mul(b0, target_q, cnt), cnt), a0, b0))

    st, salt = splitmix64(st)
    dp_tab = {}
    recent = [[None] * 8 for _ in range(lanes_n)]
    mask = (1 << w_bits) - 1 if w_bits > 0 else 0
    walk_steps = 0
    for rnd in range(400000):
        pairs = []
        nab = []
        for li, (pt, ac, bc) in enumerate(lanes):
            if pt is None:
                spt, da, db = table[0]
                pairs.append((None, spt))
                nab.append(((ac + da) % R, (bc + db) % R))
            else:
                rx = pt[0]
                in_cyc = rx in recent[li]
                recent[li][rnd & 7] = rx
                if in_cyc:
                    pairs.append((pt, pt))
                    nab.append(((2 * ac) % R, (2 * bc) % R))
                else:
                    idx = (((rx + salt) & 0xFFFFFFFFFFFFFFFF) * 0x9E3779B97F4A7C15 >> 59) & 31
                    spt, da, db = table[idx]
                    pairs.append((pt, spt))
                    nab.append(((ac + da) % R, (bc + db) % R))
        npts = [ec_add(pairs[0][0], pairs[0][1], cnt)] if lanes_n == 1 else batch_add(pairs, cnt)
        walk_steps += lanes_n
        for li in range(lanes_n):
            pt, ac, bc = canon(npts[li], nab[li][0], nab[li][1])
            lanes[li] = (pt, ac, bc)
            if pt is None:
                continue
            rx, ry = pt
            if (rx & mask) == 0:
                if rx in dp_tab:
                    oy, oa, ob = dp_tab[rx]
                    a2, b2 = (oa, ob) if oy == ry else ((-oa) % R, (-ob) % R)
                    den = (bc - b2) % R
                    if den != 0:
                        cnt.inv += 1
                        cnt.mul += 1
                        dlog = ((a2 - ac) * pow(den, R - 2, R)) % R
                        if ec_mul(dlog, G_PT, cnt) == target_q:
                            return dlog, cnt.priced(), walk_steps
                    st, r1 = splitmix64(st)
                    st, r2 = splitmix64(st)
                    ar = 1 + (r1 % (R - 1))
                    br = 1 + (r2 % (R - 1))
                    lanes[li] = canon(ec_add(ec_mul(ar, G_PT, cnt), ec_mul(br, target_q, cnt), cnt), ar, br)
                else:
                    dp_tab[rx] = (ry, ac, bc)
    raise RuntimeError("DP Pollard rho did not converge")


def main() -> int:
    seed = int(os.environ["OTTO_SEED"])
    arm = os.environ["OTTO_ARM"]
    metrics_path = os.environ["OTTO_METRICS"]

    root = bytes.fromhex("38524542c226ae8e587c1481106cb1702b36b39ad264e0e7daf490363be3bf2c")
    h = hashlib.sha256(b"arm2_dlp_targets" + root).digest()
    base_u64 = int.from_bytes(h[:8], "little") ^ ((seed * 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF)
    _, rnd = splitmix64(base_u64)
    x_secret = 1 + (rnd % (R - 1))

    setup_cnt = Counter()
    target_q = ec_mul(x_secret, G_PT, setup_cnt)

    w_seed = int.from_bytes(hashlib.sha256(b"arm2_walk_salt" + root).digest()[:8], "little") ^ seed
    if arm in ("rho_w4", "rho_w4_aa"):
        dlog, ops, steps = run_rho(target_q, 4, w_seed)
    elif arm == "enc02_w4":
        dlog, ops, steps = run_enc02(target_q, 4, w_seed)
    elif arm == "enc02_w0":
        dlog, ops, steps = run_enc02(target_q, 0, w_seed)
    else:
        raise ValueError(f"unknown arm: {arm}")

    assert dlog == x_secret, f"blind dlog mismatch: {dlog} != {x_secret}"
    metrics = {
        "priced_fp_ops": int(ops),
        "walk_steps": int(steps),
        "verified_blind_dlog": 1,
    }
    with open(metrics_path, "w", encoding="utf-8") as fh:
        json.dump(metrics, fh)
    print(json.dumps(metrics))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
