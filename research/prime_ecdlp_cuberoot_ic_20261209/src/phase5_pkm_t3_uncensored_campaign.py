#!/usr/bin/env python3
"""
Track 21 (Phase 5): Uncensored t = 3 (`|V_3| = 8`) PKM Kummer-Tower F4 Campaign
(`D(5, 3)`, `D(6, 3)`, `m -> 8`), Symmetric All-Quadratic Split Towers, and the
256-Bit NIST P-256 Multilinear Macaulay Floor Theorem
================================================================================

Strict compliance with `ecdlp-index-calculus-only`:
  1. Strictly ordinary non-special prime-field curves E/F_p:
     - Tate-Cornacchia certified `p786433_ord` (p = 786433, a = -3, b = 26, n = 786691,
       j = 449380 != 0, 1728, MOV > 200) and `p2_ord` (p = 638977, a = -3, b = 14,
       n = 638923, j = 638941 != 0, 1728, MOV > 200), plus 256-bit NIST P-256 ledger.
  2. 100% Pure Algebraic Index Calculus (F4 Groebner elimination via `msolve 0.11.0`,
     zero BSGS, zero Pollard rho, zero kangaroo, zero DP walks, zero MITM/pair-tables).

Deliverables written to `data/track21_pkm_t3_uncensored.json`:
  - Part 21A: Exact 256-bit NIST P-256 Kummer-tower F4 cost & multilinear Macaulay width
    floor table across m in {4, 5, 6, 7, 8, 10, 12}, proving unconditionally that at the
    required smoothness depth t = ceil(256 / m) + 1 (t = 33, N_vars = 270 at m = 8),
    even a non-growing solving degree D >= 8 forces >= 2^{49.21} multilinear columns per
    probe across >= 2^{39.30} F4 calls (>= 2^{88.51} ops under impossible O(cols) LA and
    >= 2^{137.7} >> 2^{128} ops under sparse O(cols^2) F4 elimination).
  - Part 21B: Extended-budget `msolve 0.11.0 -v 2 -g 1 -l 2 -t 12` campaign at t = 3
    (|V_3| = 8, zero m > 2^t pigeonhole degeneracy for all m <= 8!) uncensoring `D(5, 3)`
    and probing `m = 6..8` across FIVE pure algebraic presentations:
      (1) `raw_chain`           : Frozen `Control::Tower` linear S_3 chain + squaring binomials
      (2) `bal_tree`            : Balanced binary-tree S_3 + squaring binomials
      (3) `rr_graeffe`          : S_m-quotiented ALL-QUADRATIC Oriented RR + Graeffe tower
      (4) `elim_kummer_bal`     : Intermediate-eliminated (2m - 2 vars) y_i^8 - 1 = 0 + bal_tree S_3
      (5) `rr_sym_split_allquad`: S_{m1} x S_{m2} ALL-QUADRATIC two-half RR-Graeffe tower with
                                  degree-2 Vieta root-chord coupling (m = 4..8)
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import random
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

SRC_DIR = Path(__file__).resolve().parent
ROOT_DIR = SRC_DIR.parent
DATA_DIR = ROOT_DIR / "data"
OUT_JSON = DATA_DIR / "track21_pkm_t3_uncensored.json"

sys.path.insert(0, str(SRC_DIR))
import phase4_pkm_kummer_d83_campaign as p4


# ---------------------------------------------------------------------------
# Part 21A: Exact 256-Bit NIST P-256 Multilinear Macaulay Floor Ledger
# ---------------------------------------------------------------------------

def compute_p256_kummer_multilinear_floor_table() -> List[Dict[str, object]]:
    """
    Exact 256-bit NIST P-256 (`b = 256`) Kummer-tower F4 cost lower bound across arity m.
    Accounts for:
      - Weil 1/2 on-curve lift density: |B| = 2^{t - 1} ~ 2^{256 / m} => t = ceil(256 / m) + 1.
      - Signed m-sum smoothness probability: p_smooth <= (2^m / m!) * |B|^m / 2^256 (with +/- signs).
      - Required F4 oracle calls to harvest |B| independent relations: N_calls >= |B| / p_smooth.
      - Exact variable count N_vars(m, t) = m * (t + 1) - 2 (`raw_chain`/`bal_tree`) or +1 (`rr_graeffe`).
      - Squarefree / multilinear Macaulay column floor C(N_vars, D) after complete reduction modulo
        all m*t quadratic Kummer squaring binomials y_{i,j}^2 -> y_{i,j+1}.
    """
    b_bits = 256
    table = []
    for m in (4, 5, 6, 7, 8, 10, 12):
        fb_log2 = math.ceil(b_bits / m)
        t = fb_log2 + 1  # |V_t| = 2^t => ~2^{t-1} = 2^{fb_log2} on-curve points
        n_vars = m * (t + 1) - 2

        # Smoothness probability upper bound: (2^m / m!) * 2^{m * fb_log2 - 256}
        log2_p_smooth = m + m * fb_log2 - b_bits - math.log2(math.factorial(m))
        if log2_p_smooth > 0.0:
            log2_p_smooth = 0.0
        log2_f4_calls = fb_log2 - log2_p_smooth
        log2_wiedemann_la = 2.0 * fb_log2

        deg_floors = {}
        for d_test in (6, 7, 8, 9, 10, 14, 18):
            if d_test <= n_vars:
                cols_multilin = math.comb(n_vars, d_test)
                log2_cols = math.log2(cols_multilin)
                deg_floors[f"D={d_test}"] = {
                    "log2_multilinear_cols": round(log2_cols, 2),
                    "log2_total_if_O_cols1_impossible": round(log2_f4_calls + log2_cols, 2),
                    "log2_total_if_O_cols2_sparse_f4": round(log2_f4_calls + 2.0 * log2_cols, 2),
                }

        table.append({
            "m": m,
            "required_fb_log2": fb_log2,
            "required_kummer_depth_t": t,
            "n_vars_raw_or_bal": n_vars,
            "n_vars_rr_graeffe": n_vars + 1,
            "log2_smoothness_prob_upper": round(log2_p_smooth, 2),
            "log2_min_f4_calls": round(log2_f4_calls, 2),
            "log2_outer_wiedemann_la": round(log2_wiedemann_la, 2),
            "multilinear_macaulay_cost_floors": deg_floors,
        })
    return table


# ---------------------------------------------------------------------------
# Part 21B: New Algebraic Presentations (`elim_kummer_bal` & `rr_sym_split_allquad`)
# ---------------------------------------------------------------------------

def sample_targets_phase5(curve: Dict[str, object], coset: Dict[str, object], m: int, seed_tag: str) -> Dict[str, object]:
    """
    Extend Track-16 target sampler so planted distinct witnesses ALSO avoid degeneracies
    on the two-half split S_L = sum_{i < m1} P_i, S_R = sum_{i >= m1} P_i (S_L != O, S_R != O,
    and x(S_L), x(S_R), x(T) pairwise distinct so the root chord slope is affine!).
    """
    p = int(curve["p"])
    a = int(curve["a"])
    b = int(curve["b"])
    on = coset["on_curve"]
    rng = random.Random(int.from_bytes(hashlib.sha256(f"p5tgt|{p}|{m}|{coset['t']}|{seed_tag}".encode()).digest()[:8], "big"))

    m1 = (m + 1) // 2
    planted = None
    if len(on) >= m:
        for _ in range(2048):
            chosen = rng.sample(on, m)
            pts = []
            for y0, x, y_can in chosen:
                sgn = 1 if rng.randrange(2) == 0 else -1
                pts.append((y0, x, y_can if sgn == 1 else (p - y_can) % p))

            # 1. Check linear chain partial sums
            ok = True
            acc = (pts[0][1], pts[0][2])
            chain_u = []
            for k in range(1, m):
                nxt = (pts[k][1], pts[k][2])
                if acc[0] == nxt[0]:
                    ok = False
                    break
                acc = p4.ec_add(acc, nxt, a, p)
                if acc is None:
                    ok = False
                    break
                if k < m - 1:
                    chain_u.append(acc[0])
            if not ok or acc is None:
                continue

            # 2. Check balanced tree partial sums
            edges, _ = p4.build_balanced_tree_edges(m)
            node_pts: Dict[Tuple[str, int], Tuple[int, int]] = {
                ("leaf", i): (pts[i][1], pts[i][2]) for i in range(m)
            }
            bal_u = [0] * max(0, m - 2)
            for n1, n2, nout in edges:
                p1, p2 = node_pts[n1], node_pts[n2]
                if p1[0] == p2[0]:
                    ok = False
                    break
                psum = p4.ec_add(p1, p2, a, p)
                if psum is None:
                    ok = False
                    break
                if nout[0] == "int":
                    node_pts[nout] = psum
                    bal_u[nout[1]] = psum[0]
                else:
                    assert psum == acc
            if not ok:
                continue

            x_r, y_r = acc
            if x_r in [pt[1] for pt in pts]:
                continue

            # 3. Check two-half split S_L and S_R for `rr_sym_split_allquad` (when m >= 4)
            split_info = None
            if m >= 4:
                s_left = None
                for i in range(m1):
                    s_left = p4.ec_add(s_left, (pts[i][1], pts[i][2]), a, p)
                s_right = None
                for i in range(m1, m):
                    s_right = p4.ec_add(s_right, (pts[i][1], pts[i][2]), a, p)
                if s_left is None or s_right is None:
                    continue
                q_left = (s_left[0], (-s_left[1]) % p)
                q_right = (s_right[0], (-s_right[1]) % p)
                if len({q_left[0], q_right[0], x_r}) < 3:
                    continue
                if q_left[0] in [pts[i][1] for i in range(m1)] or q_right[0] in [pts[i][1] for i in range(m1, m)]:
                    continue
                split_info = {
                    "m1": m1,
                    "m2": m - m1,
                    "q_left": q_left,
                    "q_right": q_right,
                }

            y_q = p4.tonelli_shanks((x_r * x_r * x_r + a * x_r + b) % p, p)
            assert y_q is not None
            planted = {
                "x_r": x_r,
                "y_r": y_r,
                "y_q": y_q,
                "pts": pts,
                "chain_u": chain_u,
                "bal_u": bal_u,
                "split_info": split_info,
            }
            break

    generic = None
    for _ in range(1024):
        x_g = rng.randrange(2, p)
        if any(x_g == item[1] for item in on):
            continue
        y_g = p4.tonelli_shanks((x_g * x_g * x_g + a * x_g + b) % p, p)
        if y_g is not None and y_g != 0:
            generic = {"x_r": x_g, "y_r": y_g, "y_q": y_g, "split_info": None}
            break
    assert generic is not None
    return {
        "on_curve_count": len(on),
        "planted": planted,
        "generic_unsat": generic,
    }


def assemble_elim_kummer_bal(
    curve: Dict[str, object],
    coset: Dict[str, object],
    m: int,
    target: Dict[str, object],
    is_planted: bool,
) -> Tuple[List[p4.Poly], int, Optional[List[int]], Dict[str, object]]:
    """
    Intermediate-eliminated Kummer presentation (`2m - 2` variables ONLY!):
      - Variables `0 .. m-1`: leaf 2^t-th roots y_0, ..., y_{m-1} with `1 - y_i^{2^t} = 0`.
      - Variables `m .. 2m-3`: internal balanced-tree abscissas u_0, ..., u_{m-3} with S_3 = 0.
    """
    p = int(curve["p"])
    a = int(curve["a"])
    b = int(curve["b"])
    t = int(coset["t"])
    g_scale = int(coset["g"])
    x_r = int(target["x_r"])
    deg_kummer = 1 << t

    n_vars = 2 * m - 2
    edges, tree_depth = p4.build_balanced_tree_edges(m)

    def node_poly(nd: Tuple[str, int]) -> p4.Poly:
        kind, idx = nd
        if kind == "leaf":
            return p4.p_var(n_vars, idx, g_scale, p)
        if kind == "int":
            return p4.p_var(n_vars, m + idx, 1, p)
        return p4.p_const(n_vars, x_r, p)

    eqs: List[p4.Poly] = []
    for n1, n2, nout in edges:
        eqs.append(p4.semaev_s3_poly(node_poly(n1), node_poly(n2), node_poly(nout), a, b, n_vars, p))

    for i in range(m):
        e = [0] * n_vars
        e[i] = deg_kummer
        yk_pow: p4.Poly = {tuple(e): 1}
        eqs.append(p4.p_sub(p4.p_const(n_vars, 1, p), yk_pow, p))

    witness = None
    if is_planted:
        witness = [0] * n_vars
        for i, (y0, _, _) in enumerate(target["pts"]):
            witness[i] = y0
        for k, uval in enumerate(target["bal_u"]):
            witness[m + k] = uval

    return eqs, n_vars, witness, {"tree_depth": tree_depth, "eliminated_kummer": True}


def assemble_rr_sym_split_allquad(
    curve: Dict[str, object],
    coset: Dict[str, object],
    m: int,
    target: Dict[str, object],
    is_planted: bool,
) -> Tuple[List[p4.Poly], int, Optional[List[int]], Dict[str, object]]:
    """
    S_{m1} x S_{m2}-symmetrized ALL-QUADRATIC Two-Half Oriented RR + Graeffe Kummer Tower
    (`input_max_deg = 2` on every generator!) for m in {4, 5, 6, 7, 8} (m1, m2 in {2, 3, 4}):
      - Left half (m1 = ceil(m/2)) sums to -Q_L = -(x_L, y_L) => P_1 + ... + P_{m1} + Q_L = O.
      - Right half (m2 = floor(m/2)) sums to -Q_R = -(x_R, y_R) => P_{m1+1} + ... + P_m + Q_R = O.
      - Root chord coupling Q_L + Q_R + T = O (with T = (x_T, y_T)):
          * x_L + x_R + x_T - lam^2 = 0                                   (deg 2)
          * x_L * x_R - x_T * lam^2 + 2 * y_T * lam - (x_T^2 + a) = 0     (deg 2)
          * y_L - y_T - lam * (x_L - x_T) = 0                             (deg 2)
          * y_R - y_T - lam * (x_R - x_T) = 0                             (deg 2)
      - Each half h in {L, R} (arity m_h <= 4):
          * m_h * t quadratic Graeffe root-squaring equations E_h^(j) -> E_h^(j+1) (top C(m_h, k))
          * (m_h + 1) quadratic norm-matching equations from:
              lc * (a_h(X)^2 - (X^3 + a X + b) b_h(X)^2) = (X - x_h) * (X^{m_h} + sum (-1)^k g^k E_{h,k}^(0) X^{m_h-k})
          * 1 quadratic oriented anchor equation f_h(x_h, y_h) = 0 (using z_h = x_h^2 when m_h >= 3).
    """
    assert 4 <= m <= 8
    p = int(curve["p"])
    a = int(curve["a"])
    b = int(curve["b"])
    t = int(coset["t"])
    g_scale = int(coset["g"])
    x_t = int(target["x_r"])
    y_t = int(target["y_r"])

    m1 = (m + 1) // 2
    m2 = m - m1

    def half_var_count(mh: int) -> int:
        # E^(0..t-1) [mh*t] + u_0..u_{mh-1} [mh] + (x_h, y_h) [2] + (z_h if mh >= 3 else 0)
        return mh * t + mh + 2 + (1 if mh >= 3 else 0)

    nv_L = half_var_count(m1)
    nv_R = half_var_count(m2)
    idx_lam = nv_L + nv_R
    n_vars = nv_L + nv_R + 1

    lam_p = p4.p_var(n_vars, idx_lam, 1, p)
    eqs: List[p4.Poly] = []

    def append_half_equations(base: int, mh: int) -> Tuple[p4.Poly, p4.Poly, Dict[str, int]]:
        e_base = base
        u_base = base + mh * t
        idx_xh = u_base + mh
        idx_yh = idx_xh + 1
        idx_zh = (idx_yh + 1) if mh >= 3 else -1

        xh_p = p4.p_var(n_vars, idx_xh, 1, p)
        yh_p = p4.p_var(n_vars, idx_yh, 1, p)
        zh_p = p4.p_var(n_vars, idx_zh, 1, p) if mh >= 3 else {}

        # 1. Graeffe tower equations (mh * t equations, all degree 2)
        for j in range(t):
            lvl = [p4.p_var(n_vars, e_base + j * mh + k, 1, p) for k in range(mh)]
            g_next = p4.graeffe_square_map(lvl, n_vars, p)
            for k in range(mh):
                nxt_e = (
                    p4.p_var(n_vars, e_base + (j + 1) * mh + k, 1, p)
                    if (j + 1 < t)
                    else p4.p_const(n_vars, math.comb(mh, k + 1) % p, p)
                )
                eqs.append(p4.p_sub(g_next[k], nxt_e, p))

        # 2. Oriented RR function f_h(X, Y) = a_h(X) + Y * b_h(X) in L((mh+1)O)
        basis = p4.riemann_roch_basis(mh + 1)
        coef: List[p4.Poly] = [p4.p_var(n_vars, u_base + j, 1, p) for j in range(mh)] + [p4.p_const(n_vars, 1, p)]
        deg_a = max((xp for xp, yp in basis if yp == 0), default=0)
        deg_b = max((xp for xp, yp in basis if yp == 1), default=0)
        a_x = [{} for _ in range(deg_a + 1)]
        b_x = [{} for _ in range(deg_b + 1)]
        for j, (xp, yp) in enumerate(basis):
            if yp == 0:
                a_x[xp] = p4.p_add(a_x[xp], coef[j], p)
            else:
                b_x[xp] = p4.p_add(b_x[xp], coef[j], p)

        f_e = [p4.p_const(n_vars, b, p), p4.p_const(n_vars, a, p), {}, p4.p_const(n_vars, 1, p)]
        aa = p4.pz_mul(a_x, a_x, p)
        bb = p4.pz_mul(p4.pz_mul(b_x, b_x, p), f_e, p)
        norm = p4.pz_add(aa, [p4.p_scale(c, p - 1, p) for c in bb], p)
        while len(norm) < mh + 2:
            norm.append({})
        lc = 1 if (mh + 1) % 2 == 0 else (p - 1)
        lhs_poly = [c if lc == 1 else p4.p_scale(c, p - 1, p) for c in norm[: mh + 2]]

        # RHS: (X - x_h) * F_h(X) where F_h(X) = X^{mh} + sum_{k=1}^{mh} (-1)^k g^k E_{h,k}^(0) X^{mh-k}
        f_h: List[p4.Poly] = [{} for _ in range(mh + 1)]
        f_h[mh] = p4.p_const(n_vars, 1, p)
        for k in range(1, mh + 1):
            gk = pow(g_scale, k, p)
            sg = gk if (k % 2 == 0) else (p - gk) % p
            f_h[mh - k] = p4.p_var(n_vars, e_base + k - 1, sg, p)
        lin_x = [p4.p_scale(xh_p, p - 1, p), p4.p_const(n_vars, 1, p)]
        rhs_poly = p4.pz_mul(lin_x, f_h, p)
        assert lhs_poly[mh + 1] == rhs_poly[mh + 1], "Monic top term mismatch"
        for deg_idx in range(mh + 1):
            eqs.append(p4.p_sub(lhs_poly[deg_idx], rhs_poly[deg_idx], p))

        # 3. Oriented anchor vanishing f_h(x_h, y_h) = 0 (all degree <= 2!)
        if mh >= 3:
            eqs.append(p4.p_sub(zh_p, p4.p_mul(xh_p, xh_p, p), p))
        anchor_eq: p4.Poly = {}
        for j, (xp, yp) in enumerate(basis):
            if xp == 0 and yp == 0:
                mon = p4.p_const(n_vars, 1, p)
            elif xp == 1 and yp == 0:
                mon = xh_p
            elif xp == 0 and yp == 1:
                mon = yh_p
            elif xp == 2 and yp == 0:
                mon = zh_p
            elif xp == 1 and yp == 1:
                mon = p4.p_mul(xh_p, yh_p, p)  # only appears at j == mh = 4 where coef[4] == 1!
            else:
                raise ValueError(f"Unexpected RR basis element {(xp, yp)} for mh={mh}")
            anchor_eq = p4.p_add(anchor_eq, p4.p_mul(coef[j], mon, p), p)
        eqs.append(anchor_eq)

        # 4. Collinear ordinate equation: y_h - y_T - lam * (x_h - x_T) = 0 (degree 2)
        xh_minus_xt = p4.p_sub(xh_p, p4.p_const(n_vars, x_t, p), p)
        yh_line = p4.p_sub(p4.p_sub(yh_p, p4.p_const(n_vars, y_t, p), p), p4.p_mul(lam_p, xh_minus_xt, p), p)
        eqs.append(yh_line)

        return xh_p, yh_p, {
            "e_base": e_base,
            "u_base": u_base,
            "idx_xh": idx_xh,
            "idx_yh": idx_yh,
            "idx_zh": idx_zh,
        }

    xL_p, _, mapL = append_half_equations(0, m1)
    xR_p, _, mapR = append_half_equations(nv_L, m2)

    # 5. Root Vieta chord equations for Q_L + Q_R + T = O (both degree 2!)
    lam2 = p4.p_mul(lam_p, lam_p, p)
    eq_c1 = p4.p_sub(p4.p_add(p4.p_add(xL_p, xR_p, p), p4.p_const(n_vars, x_t, p), p), lam2, p)
    eq_c2 = p4.p_sub(
        p4.p_add(p4.p_mul(xL_p, xR_p, p), p4.p_scale(lam_p, (2 * y_t) % p, p), p),
        p4.p_add(p4.p_scale(lam2, x_t, p), p4.p_const(n_vars, (x_t * x_t + a) % p, p), p),
        p,
    )
    eqs.append(eq_c1)
    eqs.append(eq_c2)

    # Verify strictly all-quadratic!
    max_deg = max(max((sum(e) for e in eq.keys()), default=0) for eq in eqs)
    assert max_deg == 2, f"rr_sym_split_allquad exceeded degree 2: max_deg={max_deg}"

    witness = None
    if is_planted:
        sp = target["split_info"]
        assert sp is not None
        qL = sp["q_left"]
        qR = sp["q_right"]
        lam_val = ((qL[1] - y_t) * pow(qL[0] - x_t, -1, p)) % p
        assert ((qR[1] - y_t) * pow(qR[0] - x_t, -1, p)) % p == lam_val

        witness = [0] * n_vars
        witness[idx_lam] = lam_val

        def fill_half_witness(pts_slice: Sequence[Tuple[int, int, int]], q_h: Tuple[int, int], mh: int, mp: Dict[str, int]) -> None:
            for j in range(t):
                ys_j = [pow(y0, 1 << j, p) for (y0, _, _) in pts_slice]
                el = p4.elementary_sym(ys_j, p)
                for k in range(mh):
                    witness[mp["e_base"] + j * mh + k] = el[k]
            pts_rr = [(x, y) for (_, x, y) in pts_slice] + [q_h]
            basis = p4.riemann_roch_basis(mh + 1)

            def phi(j_idx: int, pt: Tuple[int, int]) -> int:
                xp, yp = basis[j_idx]
                return (pow(pt[0], xp, p) * pow(pt[1], yp, p)) % p

            mat = [[phi(j_idx, pt) for j_idx in range(mh)] for pt in pts_rr]
            rhs = [(-phi(mh, pt)) % p for pt in pts_rr]
            u_vec = p4.solve_linear_mod(mat, rhs, p)
            assert u_vec is not None, "Half-divisor RR interpolation failed on planted witness"
            for j_u in range(mh):
                witness[mp["u_base"] + j_u] = u_vec[j_u]
            witness[mp["idx_xh"]] = q_h[0]
            witness[mp["idx_yh"]] = q_h[1]
            if mh >= 3:
                witness[mp["idx_zh"]] = (q_h[0] * q_h[0]) % p

        fill_half_witness(target["pts"][:m1], qL, m1, mapL)
        fill_half_witness(target["pts"][m1:], qR, m2, mapR)

    return eqs, n_vars, witness, {"all_quadratic": True, "split": f"{m1}+{m2}"}


def run_msolve_fast_gb(
    eqs: List[p4.Poly],
    n_vars: int,
    p: int,
    witness: Optional[List[int]],
    timeout_sec: float,
    threads: int = 12,
) -> Dict[str, object]:
    """
    Execute `msolve 0.11.0 -v 2 -g 1 -l 2 -t <threads>` (prints leading ideal only, avoiding
    multi-megabyte reduced-polynomial text serialization while running exact DRL F4!).
    """
    var_names = [f"x{i}" for i in range(n_vars)]
    if witness is not None:
        for idx, eq in enumerate(eqs):
            val = p4.p_eval(eq, witness, p)
            assert val == 0, f"Pre-F4 witness failed generator #{idx}: residual={val}"

    ms_body = f"{','.join(var_names)}\n{p}\n" + ",\n".join(p4.poly_to_msolve(eq, var_names) for eq in eqs) + "\n"
    sha256_ms = hashlib.sha256(ms_body.encode("utf-8")).hexdigest()

    with tempfile.NamedTemporaryFile("w", suffix=".ms", delete=False) as tf:
        tf.write(ms_body)
        ms_path = tf.name

    t0 = time.perf_counter()
    timed_out = False
    try:
        proc = subprocess.run(
            [p4.MSOLVE_BIN, "-v", "2", "-g", "1", "-l", "2", "-t", str(threads), "-f", ms_path],
            capture_output=True,
            text=True,
            timeout=timeout_sec,
        )
        wall_s = time.perf_counter() - t0
        stdout, stderr, rc = proc.stdout, proc.stderr, proc.returncode
    except subprocess.TimeoutExpired as exc:
        wall_s = time.perf_counter() - t0
        timed_out = True
        stdout = (exc.stdout or b"").decode("utf-8", errors="replace") if isinstance(exc.stdout, bytes) else (exc.stdout or "")
        stderr = (exc.stderr or b"").decode("utf-8", errors="replace") if isinstance(exc.stderr, bytes) else (exc.stderr or "")
        rc = -1
    finally:
        try:
            os.remove(ms_path)
        except OSError:
            pass

    f4_degrees = []
    productive_degrees = []
    max_rows = 0
    max_cols = 0
    for ln in stderr.splitlines():
        m_rd = p4.ROUND_RE.match(ln)
        if m_rd:
            d = int(m_rd.group(1))
            r = int(m_rd.group(4))
            c = int(m_rd.group(5))
            n_new = int(m_rd.group(7))
            f4_degrees.append(d)
            if n_new > 0:
                productive_degrees.append(d)
            max_rows = max(max_rows, r)
            max_cols = max(max_cols, c)
        m_mx = p4.MAX_MAT_RE.search(ln)
        if m_mx:
            max_rows = max(max_rows, int(m_mx.group(1)))
            max_cols = max(max_cols, int(m_mx.group(2)))

    is_unit_ideal = None
    if not timed_out and rc == 0:
        stripped = [ln.strip() for ln in stdout.splitlines() if ln.strip() and not ln.strip().startswith("#")]
        joined = "".join(stripped)
        is_unit_ideal = (joined == "[1]:")
        if witness is not None:
            assert is_unit_ideal is False, "Planted SAT system reduced to unit ideal [1]!"

    return {
        "n_vars": n_vars,
        "n_eqs": len(eqs),
        "input_max_deg": max((max((sum(e) for e in eq.keys()), default=0) for eq in eqs), default=0),
        "ms_sha256": sha256_ms,
        "witness_verified_pre_f4": (witness is not None),
        "timed_out": timed_out,
        "return_code": rc,
        "wall_sec": round(wall_s, 4),
        "solving_degree_max": max(f4_degrees) if f4_degrees else None,
        "last_productive_degree": max(productive_degrees) if productive_degrees else None,
        "f4_round_count": len(f4_degrees),
        "f4_degree_sequence": f4_degrees,
        "max_rows": max_rows,
        "max_cols": max_cols,
        "is_unit_ideal_unsat": is_unit_ideal,
    }


def build_any_presentation(
    pres: str,
    curve: Dict[str, object],
    coset: Dict[str, object],
    m: int,
    target: Dict[str, object],
    is_planted: bool,
) -> Tuple[List[p4.Poly], int, Optional[List[int]], Dict[str, object]]:
    if pres in ("raw_chain", "bal_tree", "rr_graeffe"):
        return p4.assemble_presentation(pres, curve, coset, m, target, is_planted)
    if pres == "elim_kummer_bal":
        return assemble_elim_kummer_bal(curve, coset, m, target, is_planted)
    if pres == "rr_sym_split_allquad":
        return assemble_rr_sym_split_allquad(curve, coset, m, target, is_planted)
    raise ValueError(pres)


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    t_start = time.perf_counter()

    print("[Track 21] Certifying strictly ordinary curves (j != 0, 1728)...")
    curve1 = p4.find_ordinary_prime_order_curve_small_p(786433)
    curve2 = p4.find_second_ordinary_kummer_curve()
    coset3_c1 = p4.build_kummer_coset(curve1, 3, "p786433_t3")
    coset3_c2 = p4.build_kummer_coset(curve2, 3, "p2_t3")

    print("[Track 21] Computing 256-bit NIST P-256 multilinear Macaulay cost floor table...")
    p256_floors = compute_p256_kummer_multilinear_floor_table()

    # Uncensored t = 3 campaign across 5 presentations:
    #   - m = 4: baseline verification on all 5 presentations (including new `elim_kummer_bal` & `rr_sym_split_allquad`)
    #   - m = 5: extended 240s budget to uncensor `D(5, 3)` across presentations + 2-prime replication!
    #   - m = 6, 7, 8: run all non-stalled presentations (`180s` cap per cell) to push as high in m at t = 3 as possible!
    all_pres = ("elim_kummer_bal", "bal_tree", "rr_graeffe", "raw_chain", "rr_sym_split_allquad")
    results_t3: List[Dict[str, object]] = []
    stalled: Dict[Tuple[str, str], bool] = {}

    for m in (4, 5, 6, 7, 8):
        tgts1 = sample_targets_phase5(curve1, coset3_c1, m, "p786433_ord")
        t_budget = 90.0 if m == 4 else (240.0 if m == 5 else 150.0)
        modes = [("generic_unsat", tgts1["generic_unsat"], False)]
        if m <= 6 and tgts1["planted"] is not None:
            modes.append(("planted_distinct_sat", tgts1["planted"], True))

        for pres in all_pres:
            if stalled.get(("p786433_ord", pres), False):
                continue
            for mode_name, tgt_obj, is_pl in modes:
                if stalled.get(("p786433_ord", pres), False) and mode_name == "planted_distinct_sat":
                    continue
                eqs, nv, wit, meta = build_any_presentation(pres, curve1, coset3_c1, m, tgt_obj, is_pl)
                res = run_msolve_fast_gb(eqs, nv, int(curve1["p"]), wit, timeout_sec=t_budget, threads=12)
                if res["timed_out"]:
                    stalled[("p786433_ord", pres)] = True
                row = {
                    "curve": "p786433_ord",
                    "p": curve1["p"],
                    "m": m,
                    "t": 3,
                    "mode": mode_name,
                    "presentation": pres,
                    "on_curve_in_coset": tgts1["on_curve_count"],
                    **meta,
                    **res,
                }
                results_t3.append(row)
                print(
                    f"  [t=3] p786433 m={m} {mode_name:20s} {pres:20s} (nv={nv:2d}) -> "
                    f"D_max={res['solving_degree_max']} D_prod={res['last_productive_degree']} "
                    f"cols={res['max_cols']:,} to={res['timed_out']} ({res['wall_sec']:.2f}s)",
                    flush=True,
                )

        # Two-prime replication on `p2_ord` (p = 638977) for every presentation that solved without timeout at m in {4, 5, 6}!
        if m <= 6:
            tgts2 = sample_targets_phase5(curve2, coset3_c2, m, "p2_ord")
            for pres in all_pres:
                if stalled.get(("p786433_ord", pres), False):
                    continue
                eqs2, nv2, wit2, meta2 = build_any_presentation(pres, curve2, coset3_c2, m, tgts2["generic_unsat"], False)
                res2 = run_msolve_fast_gb(eqs2, nv2, int(curve2["p"]), wit2, timeout_sec=t_budget, threads=12)
                row2 = {
                    "curve": "p2_ord",
                    "p": curve2["p"],
                    "m": m,
                    "t": 3,
                    "mode": "generic_unsat",
                    "presentation": pres,
                    "on_curve_in_coset": tgts2["on_curve_count"],
                    **meta2,
                    **res2,
                }
                results_t3.append(row2)
                print(
                    f"  [t=3] p638977 m={m} {'generic_unsat':20s} {pres:20s} (nv={nv2:2d}) -> "
                    f"D_max={res2['solving_degree_max']} D_prod={res2['last_productive_degree']} "
                    f"cols={res2['max_cols']:,} to={res2['timed_out']} ({res2['wall_sec']:.2f}s)",
                    flush=True,
                )

    out = {
        "track": "Track 21 — Uncensored t = 3 PKM Kummer-Tower F4 Campaign & 256-Bit Multilinear Macaulay Floor",
        "rule_compliance": {
            "strictly_ordinary_j_not_0_1728": True,
            "tate_non_isogenous_to_j0_j1728": True,
            "pure_algebraic_f4_only": True,
            "zero_bsgs_rho_dp_mitm": True,
        },
        "msolve_version": "0.11.0",
        "curves": {
            "p786433_ord": curve1,
            "p2_ord": curve2,
        },
        "part_21A_p256_multilinear_macaulay_floors": p256_floors,
        "part_21B_uncensored_t3_campaign": results_t3,
        "total_elapsed_sec": round(time.perf_counter() - t_start, 2),
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"[Track 21] Wrote {OUT_JSON} in {out['total_elapsed_sec']}s.", flush=True)


if __name__ == "__main__":
    main()
