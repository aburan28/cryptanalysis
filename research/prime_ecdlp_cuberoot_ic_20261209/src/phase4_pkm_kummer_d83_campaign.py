#!/usr/bin/env python3
"""
Track 16 (Phase 4): PKM Kummer-Tower Solving-Degree & Telescoping Quasihomogeneous
Hilbert Series Resolution up to m = 8 on Strictly Ordinary Non-Special Curves (j != 0, 1728)
===========================================================================================

Compliance with `ecdlp-index-calculus-only.md`:
  1. Strictly ordinary non-special prime-field curves E/F_p:
     - Programmatically asserts p >= 5 prime, Delta(E) != 0 mod p, j(E) != 0, 1728 mod p,
       Tate-certified non-F_p-isogeny to all j in {0, 1728} twists over F_p,
       non-supersingular (t_E != 0 mod p), non-anomalous (#E(F_p) != p),
       strictly prime order n = #E(F_p), and high MOV embedding degree ord_n(p) > 200.
  2. 100% Pure Algebraic Index Calculus:
     - Evaluates exact algebraic point-decomposition polynomial ideals via F4 Groebner
       elimination (`msolve 0.11.0 -v 2 -g 2 -l 2 -t 8`) across four presentations:
         (a) `raw_chain`     : Exact PKM `Control::Tower` biquadratic S_3 chain + Kummer squaring binomials
         (b) `bal_tree`      : Balanced binary-tree biquadratic S_3 topology + Kummer squaring binomials
         (c) `rr_graeffe`    : S_m-symmetrized ALL-QUADRATIC Riemann-Roch + Graeffe Kummer tower (`Control::Rr`)
         (d) `rrsub_graeffe` : E^(0)-eliminated Riemann-Roch + Graeffe Kummer tower (`Control::RrSub`)
     - Zero BSGS, zero Pollard rho, zero kangaroo, zero DP walks, zero MITM/collision tables.

Mathematical deliverables tested & saved to `data/track16_pkm_kummer_d83.json`:
  - Exact Telescoping Quasihomogeneous Hilbert Series Theorem:
      H_{w-PKM}(z; m, t) = (1 - z) * prod_{k=1}^m (1 - z^{2^{t+1} k}) / (1 - z^k),
      weighted Bezout root count 2^{(t+1)(m-1)}, weighted socle degree (2^{t+1}-1)*C(m,2).
  - Panel 1 (`t = 2, m = 2..8`): Direct test of `PROOF-SCOPING.md` Obligation O1 (`D(m, 2) >= m + 2`,
      including `D(8, 2)`) + the `m > 2^t` Kummer Pigeonhole Degeneracy diagnosis (`|V_2| = 4 < m`).
  - Panel 2 (`t = 3, m = 2..8`): Direct `msolve 0.11.0` F4 climb toward `D(8, 3)` across all 4
      presentations on both planted SAT and generic UNSAT targets (two certified ordinary primes).
  - Panel 3 (`t = 2..10, m in {2, 3, 4}`): Direct test of Obligation O2 (`D(m, t+1) >= D(m, t)`)
      and tower-depth growth toward realistic cryptographic Kummer heights (`t ~ (log2 p)/m`).
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import random
import re
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

ROOT_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT_DIR / "data"
OUT_JSON = DATA_DIR / "track16_pkm_kummer_d83.json"
import shutil as _shutil
MSOLVE_BIN = _shutil.which("msolve") or "/opt/homebrew/bin/msolve"


# ---------------------------------------------------------------------------
# 1. Exact Number Theory & Strictly Ordinary Non-Special Curve Hygiene Gate
# ---------------------------------------------------------------------------

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == q:
            return True
        if n % q == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def legendre(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def tonelli_shanks(n: int, p: int) -> Optional[int]:
    n %= p
    if n == 0:
        return 0
    if legendre(n, p) != 1:
        return None
    if p % 4 == 3:
        r = pow(n, (p + 1) // 4, p)
        return min(r, p - r)
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while legendre(z, p) != -1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(n, q, p)
    r = pow(n, (q + 1) // 2, p)
    while t != 1:
        i = 1
        tt = (t * t) % p
        while tt != 1:
            tt = (tt * tt) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    return min(r, p - r)


def cornacchia_4p(d: int, p: int) -> Optional[Tuple[int, int]]:
    """Solve x^2 + d * y^2 = 4 * p in positive integers (d in {3, 4})."""
    if p == 2:
        return None
    r0 = tonelli_shanks((-d) % p, p)
    if r0 is None:
        return None
    if (r0 & 1) != (d & 1):
        r0 = p - r0
    a = 2 * p
    b = r0
    lim = math.isqrt(4 * p)
    while b > lim:
        a, b = b, a % b
    rem = 4 * p - b * b
    if rem % d != 0:
        return None
    q = rem // d
    y = math.isqrt(q)
    if y * y != q:
        return None
    return (b, y)


def special_j_twist_orders(p: int) -> Dict[str, List[int]]:
    """
    Exact curve orders of all F_p-twists of j = 0 (y^2 = x^3 + b) and
    j = 1728 (y^2 = x^3 + a x) over F_p via Gauss/Jacobi sums (Cornacchia).
    By Tate's Isogeny Theorem, E/F_p is F_p-isogenous to j in {0, 1728}
    iff #E(F_p) appears in these sets.
    """
    j0_orders = set()
    if p % 3 == 2:
        j0_orders.add(p + 1)
    elif p % 3 == 1:
        sol = cornacchia_4p(3, p)
        assert sol is not None
        A, B = sol
        for sA in (-A, A):
            j0_orders.add(p + 1 - sA)
            for sB in (-B, B):
                if (sA + 3 * sB) % 2 == 0:
                    j0_orders.add(p + 1 - (sA + 3 * sB) // 2)

    j1728_orders = set()
    if p % 4 == 3:
        j1728_orders.add(p + 1)
    elif p % 4 == 1:
        sol = cornacchia_4p(4, p)
        assert sol is not None
        two_u, two_v = sol[0], 2 * sol[1]
        for t in (-two_u, two_u, -two_v, two_v):
            j1728_orders.add(p + 1 - t)

    return {
        "j0_orders": sorted(j0_orders),
        "j1728_orders": sorted(j1728_orders),
    }


def ec_add(P: Optional[Tuple[int, int]], Q: Optional[Tuple[int, int]], a: int, p: int) -> Optional[Tuple[int, int]]:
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
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k: int, P: Optional[Tuple[int, int]], a: int, p: int) -> Optional[Tuple[int, int]]:
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def mov_embedding_degree_above(p: int, n: int, threshold: int = 200) -> Tuple[bool, Optional[int]]:
    """Verify ord_n(p) > threshold (or return exact k if <= threshold)."""
    acc = 1
    p_mod = p % n
    for k in range(1, threshold + 1):
        acc = (acc * p_mod) % n
        if acc == 1:
            return (False, k)
    return (True, None)


def assert_strictly_ordinary_curve(p: int, a: int, b: int, n: int) -> Dict[str, object]:
    """Mandatory 7-point hygiene gate from `ecdlp-index-calculus-only.md`."""
    assert is_prime(p) and p >= 5, f"p={p} not prime"
    a %= p
    b %= p
    disc = (-16 * (4 * pow(a, 3, p) + 27 * pow(b, 2, p))) % p
    assert disc != 0, "Singular curve Delta == 0 mod p"
    denom = (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p
    j_inv = (1728 * 4 * pow(a, 3, p) * pow(denom, -1, p)) % p
    assert j_inv != 0, "Forbidden j(E) == 0 mod p"
    assert j_inv != (1728 % p), "Forbidden j(E) == 1728 mod p"

    assert is_prime(n), f"Curve order n={n} is not prime"
    t_frob = p + 1 - n
    assert abs(t_frob) <= 2 * math.isqrt(p) + 1, "Hasse bound violated"
    assert (t_frob % p) != 0, "Forbidden supersingular curve t == 0 mod p"
    assert n != p, "Forbidden anomalous curve #E == p"

    spec = special_j_twist_orders(p)
    assert n not in spec["j0_orders"], f"Forbidden F_p-isogeny to j=0 (n={n})"
    assert n not in spec["j1728_orders"], f"Forbidden F_p-isogeny to j=1728 (n={n})"

    high_mov, small_k = mov_embedding_degree_above(p, n, 200)
    assert high_mov, f"Forbidden low MOV embedding degree k={small_k}"

    # Verify group law order on an explicit generator G
    G = None
    for x in range(1, p):
        y = tonelli_shanks((x * x * x + a * x + b) % p, p)
        if y is not None and y != 0:
            G = (x, y)
            break
    assert G is not None and ec_mul(n, G, a, p) is None, "Generator order check failed"

    return {
        "p": p,
        "a": a,
        "b": b,
        "order_n": n,
        "trace_t": t_frob,
        "discriminant_mod_p": disc,
        "j_invariant": j_inv,
        "j_not_0_or_1728": True,
        "non_isogenous_to_j0_j1728": True,
        "non_supersingular": True,
        "non_anomalous": True,
        "mov_embedding_degree_gt_200": True,
        "v2_p_minus_1": (p - 1 & -(p - 1)).bit_length() - 1,
        "special_j_orders_excluded": spec,
    }


def find_ordinary_prime_order_curve_small_p(p: int) -> Dict[str, object]:
    """Exact point counting for p <= 2_000_000 to select deterministic a = -3 curve."""
    qr = bytearray([2]) * p
    qr[0] = 0
    for y in range(1, (p + 1) // 2):
        qr[(y * y) % p] = 1
    a = (p - 3) % p
    spec = special_j_twist_orders(p)
    excluded = set(spec["j0_orders"]) | set(spec["j1728_orders"]) | {p, p + 1}
    for b in range(1, p):
        if (4 * pow(a, 3, p) + 27 * b * b) % p == 0:
            continue
        j_inv = (1728 * 4 * pow(a, 3, p) * pow(4 * pow(a, 3, p) + 27 * b * b, -1, p)) % p
        if j_inv in (0, 1728 % p):
            continue
        pts = 1
        for x in range(p):
            c = qr[(x * x * x + a * x + b) % p]
            if c == 1:
                pts += 2
            elif c == 0:
                pts += 1
        if pts not in excluded and is_prime(pts):
            ok_mov, _ = mov_embedding_degree_above(p, pts, 200)
            if ok_mov:
                return assert_strictly_ordinary_curve(p, a, b, pts)
    raise RuntimeError(f"No ordinary prime-order curve found at p={p}")


def find_second_ordinary_kummer_curve() -> Dict[str, object]:
    """Find a second distinct Kummer-friendly prime p2 = k * 2^14 + 1 (~20 bits) for 2-prime replication."""
    for k in range(35, 120):
        p2 = k * (1 << 14) + 1
        if is_prime(p2) and p2 != 786433:
            return find_ordinary_prime_order_curve_small_p(p2)
    raise RuntimeError("No second Kummer prime found")


# ---------------------------------------------------------------------------
# 2. Exact Multivariate Polynomial Engine over F_p (Sparse Dict[Tuple, int])
# ---------------------------------------------------------------------------

Poly = Dict[Tuple[int, ...], int]


def p_const(n: int, c: int, p: int) -> Poly:
    c %= p
    return {tuple([0] * n): c} if c else {}


def p_var(n: int, idx: int, coeff: int = 1, p: int = 2) -> Poly:
    coeff %= p
    if coeff == 0:
        return {}
    e = [0] * n
    e[idx] = 1
    return {tuple(e): coeff}


def p_add(A: Poly, B: Poly, p: int) -> Poly:
    out = dict(A)
    for k, v in B.items():
        nv = (out.get(k, 0) + v) % p
        if nv:
            out[k] = nv
        else:
            out.pop(k, None)
    return out


def p_sub(A: Poly, B: Poly, p: int) -> Poly:
    out = dict(A)
    for k, v in B.items():
        nv = (out.get(k, 0) - v) % p
        if nv:
            out[k] = nv
        else:
            out.pop(k, None)
    return out


def p_scale(A: Poly, c: int, p: int) -> Poly:
    c %= p
    if c == 0 or not A:
        return {}
    return {k: (v * c) % p for k, v in A.items()}


def p_mul(A: Poly, B: Poly, p: int) -> Poly:
    if not A or not B:
        return {}
    out: Poly = {}
    for ea, va in A.items():
        for eb, vb in B.items():
            ek = tuple(x + y for x, y in zip(ea, eb))
            nv = (out.get(ek, 0) + va * vb) % p
            if nv:
                out[ek] = nv
            else:
                out.pop(ek, None)
    return out


def p_eval(A: Poly, vals: Sequence[int], p: int) -> int:
    acc = 0
    for exp, c in A.items():
        term = c
        for idx, d in enumerate(exp):
            if d:
                term = (term * pow(vals[idx], d, p)) % p
        acc = (acc + term) % p
    return acc


def poly_to_msolve(A: Poly, var_names: Sequence[str]) -> str:
    if not A:
        return "0"
    parts = []
    for exp in sorted(A.keys(), reverse=True):
        c = A[exp]
        factors = [str(c)]
        for i, d in enumerate(exp):
            if d == 1:
                factors.append(var_names[i])
            elif d > 1:
                factors.append(f"{var_names[i]}^{d}")
        parts.append("*".join(factors))
    return "+".join(parts)


def semaev_s3_poly(X1: Poly, X2: Poly, X3: Poly, a: int, b: int, n: int, p: int) -> Poly:
    """(X1 - X2)^2 X3^2 - 2((X1 + X2)(X1*X2 + a) + 2b) X3 + (X1*X2 - a)^2 - 4b(X1 + X2)."""
    diff = p_sub(X1, X2, p)
    t1 = p_mul(p_mul(diff, diff, p), p_mul(X3, X3, p), p)
    s = p_add(X1, X2, p)
    pr = p_mul(X1, X2, p)
    inner = p_add(p_mul(s, p_add(pr, p_const(n, a, p), p), p), p_const(n, 2 * b, p), p)
    t2 = p_scale(p_mul(inner, X3, p), p - 2, p)
    q = p_sub(pr, p_const(n, a, p), p)
    t3 = p_sub(p_mul(q, q, p), p_scale(s, 4 * b, p), p)
    return p_add(p_add(t1, t2, p), t3, p)


# ---------------------------------------------------------------------------
# 3. Kummer Tower & All Four Presentations (`raw_chain`, `bal_tree`, `rr`, `rrsub`)
# ---------------------------------------------------------------------------

def build_kummer_coset(curve: Dict[str, object], t: int, seed_tag: str) -> Dict[str, object]:
    """Select primitive 2^t-th root zeta and coset scale g maximizing on-curve points."""
    p = int(curve["p"])
    a = int(curve["a"])
    b = int(curve["b"])
    size = 1 << t
    assert (p - 1) % size == 0, f"2^{t} does not divide p - 1"

    h_int = int.from_bytes(hashlib.sha256(f"kummer|{p}|{t}|{seed_tag}".encode()).digest()[:8], "big")
    rng = random.Random(h_int)

    # Primitive 2^t root of unity
    while True:
        cand = rng.randrange(2, p)
        if pow(cand, (p - 1) // 2, p) == p - 1:
            zeta = pow(cand, (p - 1) >> t, p)
            break
    assert pow(zeta, size, p) == 1 and pow(zeta, size // 2, p) == p - 1

    # Search deterministically for a coset g with maximum on-curve count (prefer >= min(size, 8))
    best_g = None
    best_on = []
    for _ in range(4096):
        g = rng.randrange(2, p)
        v = [(g * pow(zeta, k, p)) % p for k in range(size)]
        on = []
        for y0_idx, x in enumerate(v):
            y = tonelli_shanks((x * x * x + a * x + b) % p, p)
            if y is not None and y != 0:
                on.append((pow(zeta, y0_idx, p), x, y))
        if len(on) > len(best_on):
            best_g = g
            best_on = on
            if len(best_on) == size:
                break
    assert best_g is not None and len(best_on) >= 2
    return {
        "t": t,
        "size": size,
        "zeta": zeta,
        "g": best_g,
        "on_curve": best_on,  # list of (y0 = x/g, x, canonical_y)
    }


def elementary_sym(vals: Sequence[int], p: int) -> List[int]:
    """Return [e_1, ..., e_m] mod p for vals of length m."""
    m = len(vals)
    dp = [0] * (m + 1)
    dp[0] = 1
    for v in vals:
        for k in range(m, 0, -1):
            dp[k] = (dp[k] + dp[k - 1] * v) % p
    return dp[1:]


def riemann_roch_basis(n_points: int) -> List[Tuple[int, int]]:
    basis = [(0, 0)]
    for pole in range(2, n_points + 1):
        if pole % 2 == 0:
            basis.append((pole // 2, 0))
        else:
            basis.append(((pole - 3) // 2, 1))
    return basis


def solve_linear_mod(mat: List[List[int]], rhs: List[int], p: int) -> Optional[List[int]]:
    rows = len(mat)
    cols = len(mat[0]) if rows else 0
    M = [row[:] for row in mat]
    b = rhs[:]
    piv_row = 0
    piv_of = [-1] * cols
    for c in range(cols):
        r_found = None
        for r in range(piv_row, rows):
            if M[r][c] != 0:
                r_found = r
                break
        if r_found is None:
            return None
        M[piv_row], M[r_found] = M[r_found], M[piv_row]
        b[piv_row], b[r_found] = b[r_found], b[piv_row]
        inv = pow(M[piv_row][c], -1, p)
        for k in range(c, cols):
            M[piv_row][k] = (M[piv_row][k] * inv) % p
        b[piv_row] = (b[piv_row] * inv) % p
        for r in range(rows):
            if r != piv_row and M[r][c] != 0:
                f = M[r][c]
                for k in range(c, cols):
                    M[r][k] = (M[r][k] - f * M[piv_row][k]) % p
                b[r] = (b[r] - f * b[piv_row]) % p
        piv_of[c] = piv_row
        piv_row += 1
    for r in range(piv_row, rows):
        if b[r] != 0:
            return None
    return [b[piv_of[c]] for c in range(cols)]


def pz_mul(A: List[Poly], B: List[Poly], p: int) -> List[Poly]:
    if not A or not B:
        return []
    out = [{} for _ in range(len(A) + len(B) - 1)]
    for i, ai in enumerate(A):
        if not ai:
            continue
        for j, bj in enumerate(B):
            if bj:
                out[i + j] = p_add(out[i + j], p_mul(ai, bj, p), p)
    return out


def pz_add(A: List[Poly], B: List[Poly], p: int) -> List[Poly]:
    L = max(len(A), len(B))
    out = [{} for _ in range(L)]
    for i in range(L):
        if i < len(A):
            out[i] = p_add(out[i], A[i], p)
        if i < len(B):
            out[i] = p_add(out[i], B[i], p)
    return out


def rr_norm_cofactor(a: int, b: int, p: int, m: int, x_q: int, y_q: int, n_vars: int, u_base: int) -> List[Poly]:
    """Exact Riemann-Roch norm cofactor G(X) = +-N(f)/(X - x_q) matching `pkm_tower_pilot.rs`."""
    basis = riemann_roch_basis(m + 1)
    top = m

    def phi_at_q(j: int) -> int:
        xp, yp = basis[j]
        return (pow(x_q, xp, p) * pow(y_q, yp, p)) % p

    coef: List[Poly] = [{} for _ in range(m + 1)]
    coef[top] = p_const(n_vars, 1, p)
    a0 = p_const(n_vars, (-phi_at_q(top)) % p, p)
    for j in range(1, top):
        coef[j] = p_var(n_vars, u_base + j - 1, 1, p)
        a0 = p_sub(a0, p_scale(coef[j], phi_at_q(j), p), p)
    coef[0] = a0

    deg_a = max((xp for xp, yp in basis if yp == 0), default=0)
    deg_b = max((xp for xp, yp in basis if yp == 1), default=0)
    a_x = [{} for _ in range(deg_a + 1)]
    b_x = [{} for _ in range(deg_b + 1)]
    for j, (xp, yp) in enumerate(basis):
        if yp == 0:
            a_x[xp] = p_add(a_x[xp], coef[j], p)
        else:
            b_x[xp] = p_add(b_x[xp], coef[j], p)

    f_e = [p_const(n_vars, b, p), p_const(n_vars, a, p), {}, p_const(n_vars, 1, p)]
    aa = pz_mul(a_x, a_x, p)
    bb = pz_mul(pz_mul(b_x, b_x, p), f_e, p)
    neg_bb = [p_scale(c, p - 1, p) for c in bb]
    norm = pz_add(aa, neg_bb, p)
    while len(norm) < m + 2:
        norm.append({})

    lc = 1 if (m + 1) % 2 == 0 else (p - 1)
    g: List[Poly] = [{} for _ in range(m + 1)]
    g[m] = norm[m + 1]
    for k in range(m, 0, -1):
        g[k - 1] = p_add(norm[k], p_scale(g[k], x_q, p), p)
    rem = p_add(norm[0], p_scale(g[0], x_q, p), p)
    assert not rem, "N(f) must be identically divisible by (X - x_q)"
    return [g[k] if lc == 1 else p_scale(g[k], p - 1, p) for k in range(m)]


def graeffe_square_map(e_lvl: List[Poly], n_vars: int, p: int) -> List[Poly]:
    """Exact Kummer (shift=0) Graeffe map G(E^(j)) -> E^(j+1) matching `pkm_tower_pilot.rs`."""
    m = len(e_lvl)
    f: List[Poly] = [{} for _ in range(m + 1)]
    f[m] = p_const(n_vars, 1, p)
    for k in range(1, m + 1):
        f[m - k] = e_lvl[k - 1] if (k % 2 == 0) else p_scale(e_lvl[k - 1], p - 1, p)
    fneg = [c if (i % 2 == 0) else p_scale(c, p - 1, p) for i, c in enumerate(f)]
    prod = [{} for _ in range(2 * m + 1)]
    for i in range(m + 1):
        for j in range(m + 1):
            prod[i + j] = p_add(prod[i + j], p_mul(f[i], fneg[j], p), p)
    sign = 1 if (m % 2 == 0) else (p - 1)
    h = [p_scale(prod[2 * j], sign, p) for j in range(m + 1)]
    # Output [E'_1, ..., E'_m] where h[m - k] = (-1)^k E'_k => E'_k = (-1)^k h[m - k]
    out = []
    for k in range(1, m + 1):
        hk = h[m - k]
        out.append(hk if (k % 2 == 0) else p_scale(hk, p - 1, p))
    return out


def build_balanced_tree_edges(m: int) -> Tuple[List[Tuple[Tuple[str, int], Tuple[str, int], Tuple[str, int]]], int]:
    """
    Build balanced binary tree of (m - 1) S_3 equations over m leaves ('leaf', 0..m-1),
    (m - 2) internal nodes ('int', 0..m-3), and root ('target', 0).
    Returns (list of (left, right, out), tree_depth).
    """
    if m == 2:
        return [(("leaf", 0), ("leaf", 1), ("target", 0))], 1
    nodes = [(("leaf", i), 0) for i in range(m)]
    int_idx = 0
    edges = []
    while len(nodes) > 2:
        nxt = []
        i = 0
        while i + 1 < len(nodes):
            if len(nodes) - i == 2 and not nxt:
                # Final 2 nodes handled outside loop
                break
            (n1, d1), (n2, d2) = nodes[i], nodes[i + 1]
            out_node = ("int", int_idx)
            int_idx += 1
            edges.append((n1, n2, out_node))
            nxt.append((out_node, max(d1, d2) + 1))
            i += 2
        while i < len(nodes):
            nxt.append(nodes[i])
            i += 1
        nodes = nxt
    assert len(nodes) == 2 and int_idx == m - 2
    (n1, d1), (n2, d2) = nodes[0], nodes[1]
    edges.append((n1, n2, ("target", 0)))
    return edges, max(d1, d2) + 1


def sample_targets(curve: Dict[str, object], coset: Dict[str, object], m: int, seed_tag: str) -> Dict[str, object]:
    """
    Construct:
      1. `planted_distinct` target (iff len(on_curve) >= m, i.e., m <= |V_t cap x(E(F_p))|;
         impossible when m > 2^t by the Kummer Pigeonhole Obstruction!).
      2. `generic_unsat` target (deterministic random curve point R not in the m-sum image).
    """
    p = int(curve["p"])
    a = int(curve["a"])
    b = int(curve["b"])
    on = coset["on_curve"]
    rng = random.Random(int.from_bytes(hashlib.sha256(f"tgt|{p}|{m}|{coset['t']}|{seed_tag}".encode()).digest()[:8], "big"))

    planted = None
    if len(on) >= m:
        for _ in range(512):
            chosen = rng.sample(on, m)
            pts = []
            for y0, x, y_can in chosen:
                sgn = 1 if rng.randrange(2) == 0 else -1
                pts.append((y0, x, y_can if sgn == 1 else (p - y_can) % p))
            # Check chain partial sums never hit O or x-collision with next point
            ok = True
            acc = (pts[0][1], pts[0][2])
            chain_u = []
            for k in range(1, m):
                nxt = (pts[k][1], pts[k][2])
                if acc[0] == nxt[0]:
                    ok = False
                    break
                acc = ec_add(acc, nxt, a, p)
                if acc is None:
                    ok = False
                    break
                if k < m - 1:
                    chain_u.append(acc[0])
            if not ok or acc is None:
                continue
            # Also check balanced-tree partial sums never hit O
            edges, _ = build_balanced_tree_edges(m)
            node_pts: Dict[Tuple[str, int], Tuple[int, int]] = {
                ("leaf", i): (pts[i][1], pts[i][2]) for i in range(m)
            }
            bal_u = [0] * max(0, m - 2)
            for n1, n2, nout in edges:
                p1, p2 = node_pts[n1], node_pts[n2]
                if p1[0] == p2[0]:
                    ok = False
                    break
                psum = ec_add(p1, p2, a, p)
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
            y_q = tonelli_shanks((x_r * x_r * x_r + a * x_r + b) % p, p)
            assert y_q is not None
            if x_r in [pt[1] for pt in pts]:
                continue
            planted = {
                "x_r": x_r,
                "y_r": y_r,
                "y_q": y_q,
                "pts": pts,
                "chain_u": chain_u,
                "bal_u": bal_u,
            }
            break

    # Deterministic generic curve point outside planted
    generic = None
    for _ in range(1024):
        x_g = rng.randrange(2, p)
        if any(x_g == item[1] for item in on):
            continue
        y_g = tonelli_shanks((x_g * x_g * x_g + a * x_g + b) % p, p)
        if y_g is not None and y_g != 0:
            generic = {"x_r": x_g, "y_r": y_g, "y_q": y_g}
            break
    assert generic is not None
    return {
        "pigeonhole_blocked_distinct": len(on) < m,
        "on_curve_count": len(on),
        "kummer_coset_size": coset["size"],
        "planted": planted,
        "generic_unsat": generic,
    }


def assemble_presentation(
    pres: str,
    curve: Dict[str, object],
    coset: Dict[str, object],
    m: int,
    target: Dict[str, object],
    is_planted: bool,
) -> Tuple[List[Poly], int, Optional[List[int]], Dict[str, object]]:
    p = int(curve["p"])
    a = int(curve["a"])
    b = int(curve["b"])
    t = int(coset["t"])
    g_scale = int(coset["g"])
    x_r = int(target["x_r"])
    y_q = int(target["y_q"])

    if pres in ("raw_chain", "bal_tree"):
        n_vars = m * t + (m - 2)
        eqs: List[Poly] = []
        if pres == "raw_chain":
            tree_depth = m - 1
            if m == 2:
                eqs.append(semaev_s3_poly(
                    p_var(n_vars, 0, g_scale, p),
                    p_var(n_vars, t, g_scale, p),
                    p_const(n_vars, x_r, p),
                    a, b, n_vars, p,
                ))
            else:
                eqs.append(semaev_s3_poly(
                    p_var(n_vars, 0, g_scale, p),
                    p_var(n_vars, t, g_scale, p),
                    p_var(n_vars, m * t + 0, 1, p),
                    a, b, n_vars, p,
                ))
                for k in range(1, m - 2):
                    eqs.append(semaev_s3_poly(
                        p_var(n_vars, m * t + k - 1, 1, p),
                        p_var(n_vars, (k + 1) * t, g_scale, p),
                        p_var(n_vars, m * t + k, 1, p),
                        a, b, n_vars, p,
                    ))
                eqs.append(semaev_s3_poly(
                    p_var(n_vars, m * t + m - 3, 1, p),
                    p_var(n_vars, (m - 1) * t, g_scale, p),
                    p_const(n_vars, x_r, p),
                    a, b, n_vars, p,
                ))
        else:
            edges, tree_depth = build_balanced_tree_edges(m)

            def node_poly(nd: Tuple[str, int]) -> Poly:
                kind, idx = nd
                if kind == "leaf":
                    return p_var(n_vars, idx * t, g_scale, p)
                if kind == "int":
                    return p_var(n_vars, m * t + idx, 1, p)
                return p_const(n_vars, x_r, p)

            for n1, n2, nout in edges:
                eqs.append(semaev_s3_poly(node_poly(n1), node_poly(n2), node_poly(nout), a, b, n_vars, p))

        # Kummer squaring binomials: y_{i, j+1} - y_{i, j}^2 = 0, and 1 - y_{i, t-1}^2 = 0
        for i in range(m):
            base = i * t
            for j in range(t):
                yj = p_var(n_vars, base + j, 1, p)
                nxt = p_var(n_vars, base + j + 1, 1, p) if (j + 1 < t) else p_const(n_vars, 1, p)
                eqs.append(p_sub(nxt, p_mul(yj, yj, p), p))

        witness = None
        if is_planted:
            witness = [0] * n_vars
            for i, (y0, _, _) in enumerate(target["pts"]):
                val = y0
                for j in range(t):
                    witness[i * t + j] = val
                    val = (val * val) % p
                assert val == 1, "Planted y0 is not a 2^t-th root of unity"
            u_list = target["chain_u"] if pres == "raw_chain" else target["bal_u"]
            for k, uval in enumerate(u_list):
                witness[m * t + k] = uval

        return eqs, n_vars, witness, {"tree_depth": tree_depth}

    elif pres in ("rr_graeffe", "rrsub_graeffe"):
        if pres == "rr_graeffe":
            n_vars = m * t + (m - 1)
            u_base = m * t
            g_cof = rr_norm_cofactor(a, b, p, m, x_r, y_q, n_vars, u_base)
            eqs = []
            for k in range(1, m + 1):
                ek_rhs = g_cof[m - k] if (k % 2 == 0) else p_scale(g_cof[m - k], p - 1, p)
                lhs = p_var(n_vars, k - 1, pow(g_scale, k, p), p)
                eqs.append(p_sub(lhs, ek_rhs, p))
            for j in range(t):
                lvl = [p_var(n_vars, j * m + k, 1, p) for k in range(m)]
                g_next = graeffe_square_map(lvl, n_vars, p)
                for k in range(m):
                    nxt_e = (
                        p_var(n_vars, (j + 1) * m + k, 1, p)
                        if (j + 1 < t)
                        else p_const(n_vars, math.comb(m, k + 1) % p, p)
                    )
                    eqs.append(p_sub(g_next[k], nxt_e, p))
        else:
            n_vars = m * (t - 1) + (m - 1)
            u_base = m * (t - 1)
            g_cof = rr_norm_cofactor(a, b, p, m, x_r, y_q, n_vars, u_base)
            e0 = []
            for k in range(1, m + 1):
                ek = g_cof[m - k] if (k % 2 == 0) else p_scale(g_cof[m - k], p - 1, p)
                e0.append(p_scale(ek, pow(pow(g_scale, k, p), -1, p), p))
            eqs = []
            for j in range(t):
                lvl = e0 if j == 0 else [p_var(n_vars, (j - 1) * m + k, 1, p) for k in range(m)]
                g_next = graeffe_square_map(lvl, n_vars, p)
                for k in range(m):
                    nxt_e = (
                        p_var(n_vars, j * m + k, 1, p)
                        if (j + 1 < t)
                        else p_const(n_vars, math.comb(m, k + 1) % p, p)
                    )
                    eqs.append(p_sub(g_next[k], nxt_e, p))

        witness = None
        if is_planted:
            # Reconstruct unique f in L((m+1)O) through P_i' and Q = (x_r, y_q) with sum P_i' + Q = O
            flip = target["y_r"] != ((-y_q) % p)
            pts_rr = [
                (x, ((-y) % p) if flip else y)
                for (_, x, y) in target["pts"]
            ] + [(x_r, y_q)]
            basis = riemann_roch_basis(m + 1)

            def phi(j_idx: int, pt: Tuple[int, int]) -> int:
                xp, yp = basis[j_idx]
                return (pow(pt[0], xp, p) * pow(pt[1], yp, p)) % p

            mat = [[phi(j_idx, pt) for j_idx in range(m)] for pt in pts_rr]
            rhs = [(-phi(m, pt)) % p for pt in pts_rr]
            c_vec = solve_linear_mod(mat, rhs, p)
            assert c_vec is not None, "Planted points failed unique RR interpolation"
            u_vals = c_vec[1:m]

            witness = [0] * n_vars
            if pres == "rr_graeffe":
                for j in range(t):
                    ys_j = [pow(y0, 1 << j, p) for (y0, _, _) in target["pts"]]
                    el = elementary_sym(ys_j, p)
                    for k in range(m):
                        witness[j * m + k] = el[k]
                for i_u, uv in enumerate(u_vals):
                    witness[u_base + i_u] = uv
            else:
                for j in range(1, t):
                    ys_j = [pow(y0, 1 << j, p) for (y0, _, _) in target["pts"]]
                    el = elementary_sym(ys_j, p)
                    for k in range(m):
                        witness[(j - 1) * m + k] = el[k]
                for i_u, uv in enumerate(u_vals):
                    witness[u_base + i_u] = uv

        return eqs, n_vars, witness, {"all_quadratic": (pres == "rr_graeffe")}

    raise ValueError(f"Unknown presentation: {pres}")


# ---------------------------------------------------------------------------
# 4. `msolve 0.11.0 -v 2 -g 2 -l 2 -t 8` Execution & Trace Parser
# ---------------------------------------------------------------------------

ROUND_RE = re.compile(r"^\s*(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s*x\s*(\d+)\s+([0-9.]+)%\s+(\d+)\s+new\s+(\d+)\s+zero")
MAX_MAT_RE = re.compile(r"max\.\s*matrix\s*data\s+(\d+)\s*x\s*(\d+)")


def run_msolve_cell(
    eqs: List[Poly],
    n_vars: int,
    p: int,
    witness: Optional[List[int]],
    timeout_sec: float = 90.0,
    threads: int = 8,
) -> Dict[str, object]:
    var_names = [f"x{i}" for i in range(n_vars)]
    if witness is not None:
        for idx, eq in enumerate(eqs):
            val = p_eval(eq, witness, p)
            assert val == 0, f"Planted witness failed generator #{idx}: residual={val}"

    ms_body = f"{','.join(var_names)}\n{p}\n" + ",\n".join(poly_to_msolve(eq, var_names) for eq in eqs) + "\n"
    sha256_ms = hashlib.sha256(ms_body.encode("utf-8")).hexdigest()

    with tempfile.NamedTemporaryFile("w", suffix=".ms", delete=False) as tf:
        tf.write(ms_body)
        ms_path = tf.name

    t0 = time.perf_counter()
    timed_out = False
    try:
        proc = subprocess.run(
            [MSOLVE_BIN, "-v", "2", "-g", "2", "-l", "2", "-t", str(threads), "-f", ms_path],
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
        m_rd = ROUND_RE.match(ln)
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
        m_mx = MAX_MAT_RE.search(ln)
        if m_mx:
            max_rows = max(max_rows, int(m_mx.group(1)))
            max_cols = max(max_cols, int(m_mx.group(2)))

    gb_len = None
    is_unit_ideal = None
    if not timed_out and rc == 0:
        m_len = re.search(r"#length of basis:\s+(\d+)", stdout)
        if m_len:
            gb_len = int(m_len.group(1))
        # Unit ideal in msolve -g 2 outputs `[1]:`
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
        "gb_basis_len": gb_len,
        "is_unit_ideal_unsat": is_unit_ideal,
    }


# ---------------------------------------------------------------------------
# 5. Exact Closed-Form Hilbert & Semi-Regular Series Computations
# ---------------------------------------------------------------------------

def poly_1d_mul_trunc(a: List[int], b: List[int], cap: int) -> List[int]:
    out = [0] * (min(len(a) + len(b) - 1, cap + 1))
    for i, va in enumerate(a):
        if va == 0 or i > cap:
            continue
        for j, vb in enumerate(b):
            if i + j > cap:
                break
            out[i + j] += va * vb
    return out


def compute_hilbert_and_sreg_table() -> List[Dict[str, object]]:
    """
    Compute exact unweighted & weighted Hilbert-series invariants across (m, t):
      1. `D_sreg_raw_dense(m, t)`: first non-positive coeff of
            (1 - z^4)^{m-1} (1 - z^2)^{m t} / (1 - z)^{m t + m - 2}
      2. `D_sreg_rr_allquad(m, t)`: first non-positive coeff of
            (1 - z^2)^{m(t+1)} / (1 - z)^{m(t+1) - 1} = (1 - z)(1 + z)^{m(t+1)}
            = ceil((m(t+1) + 1) / 2)
      3. `W_sreg_pole_weighted(m, t)`: first non-positive coeff of the exact
            telescoping weighted series (PROOF-SCOPING.md Section 3(c)):
            H_{w-PKM}(z; m, t) = (1 - z) * prod_{k=1}^m (1 - z^{2^{t+1} k}) / (1 - z^k),
            plus verify exact telescoping equality against the uncancelled product
            of all m + m*t weighted equations over all (m-1) + m*t weighted variables!
    """
    rows = []
    for t in (2, 3, 4, 8, 16, 32):
        for m in range(2, 9):
            n_raw = m * t + (m - 2)
            cap = 120
            # Unweighted dense semi-regular series for raw S_3 + squaring binomials
            num = [1]
            f4 = [1, 0, 0, 0, -1]
            f2 = [1, 0, -1]
            for _ in range(m - 1):
                num = poly_1d_mul_trunc(num, f4, cap)
            for _ in range(m * t):
                num = poly_1d_mul_trunc(num, f2, cap)
            # Divide by (1 - z)^{n_raw}
            ser = num[:] + [0] * (cap + 1 - len(num))
            for _ in range(n_raw):
                for idx in range(1, cap + 1):
                    ser[idx] += ser[idx - 1]
            d_sreg_raw = next((d for d in range(1, cap + 1) if ser[d] <= 0), None)

            n_rr = m * (t + 1) - 1
            d_sreg_rr_quad = (m * (t + 1) + 2) // 2  # first d where C(N+1, d) <= C(N+1, d-1)

            w_bezout_log2 = (t + 1) * (m - 1)
            w_socle = ((1 << (t + 1)) - 1) * (m * (m - 1) // 2)

            # Verify telescoping identity explicitly up to cap_w for t in {2, 3}
            telescoped_verified = False
            w_first_nonpos = None
            if t in (2, 3):
                cap_w = w_socle + (1 << (t + 1)) * m + 4
                # Uncancelled numerator & denominator weights
                eq_weights = [2 * k for k in range(1, m + 1)]
                for j in range(t):
                    eq_weights.extend([(1 << (j + 2)) * k for k in range(1, m + 1)])
                var_weights = list(range(1, m))
                for j in range(t):
                    var_weights.extend([(1 << (j + 1)) * k for k in range(1, m + 1)])

                def eval_weighted_series(eq_w: List[int], var_w: List[int], cmax: int) -> List[int]:
                    s = [0] * (cmax + 1)
                    s[0] = 1
                    for w in eq_w:
                        for idx in range(cmax, w - 1, -1):
                            s[idx] -= s[idx - w]
                    for w in var_w:
                        for idx in range(w, cmax + 1):
                            s[idx] += s[idx - w]
                    return s

                s_full = eval_weighted_series(eq_weights, var_weights, cap_w)
                s_tele = eval_weighted_series(
                    [(1 << (t + 1)) * k for k in range(1, m + 1)],
                    list(range(1, m)),
                    cap_w,
                )
                assert s_full == s_tele, f"Telescoping Hilbert mismatch at (m={m}, t={t})"
                telescoped_verified = True
                w_first_nonpos = next((w for w in range(1, cap_w + 1) if s_tele[w] <= 0), None)

            rows.append({
                "m": m,
                "t": t,
                "n_vars_raw": n_raw,
                "n_vars_rr": n_rr,
                "n_vars_rrsub": m * t - 1,
                "d_sreg_raw_dense": d_sreg_raw,
                "d_sreg_rr_allquad": d_sreg_rr_quad,
                "weighted_bezout_log2": w_bezout_log2,
                "weighted_socle_degree": w_socle,
                "weighted_first_nonpos_degree": w_first_nonpos,
                "telescoping_identity_verified": telescoped_verified,
                "distinct_raw_permutation_floor": math.factorial(m),
            })
    return rows


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    t_start = time.perf_counter()

    print("[Track 16] Certifying strictly ordinary non-special curves (j != 0, 1728)...")
    curve1 = find_ordinary_prime_order_curve_small_p(786433)
    curve2 = find_second_ordinary_kummer_curve()
    print(f"  Curve 1: p={curve1['p']}, b={curve1['b']}, n={curve1['order_n']}, j={curve1['j_invariant']}")
    print(f"  Curve 2: p={curve2['p']}, b={curve2['b']}, n={curve2['order_n']}, j={curve2['j_invariant']}")

    print("[Track 16] Computing & verifying exact Telescoping Quasihomogeneous Hilbert Series...")
    hilbert_table = compute_hilbert_and_sreg_table()

    # Panel 1: t = 2, m = 2..8 (Tests Obligation O1: D(m, 2) >= m + 2 & m > 2^t Pigeonhole)
    print("[Track 16] Running Panel 1: t = 2, m = 2..8 across all 4 presentations & 2 primes...")
    panel1_t2: List[Dict[str, object]] = []
    presentations = ("raw_chain", "bal_tree", "rr_graeffe", "rrsub_graeffe")
    for crv_label, crv in (("p786433_ord", curve1), ("p2_ord", curve2)):
        coset2 = build_kummer_coset(crv, 2, crv_label)
        for m in range(2, 9):
            tgts = sample_targets(crv, coset2, m, crv_label)
            modes = [("generic_unsat", tgts["generic_unsat"], False)]
            if tgts["planted"] is not None:
                modes.insert(0, ("planted_distinct_sat", tgts["planted"], True))
            for mode_name, tgt_obj, is_pl in modes:
                for pres in presentations:
                    # Limit second prime to m <= 6 so full run stays crisp while 2-prime checking O1
                    if crv_label == "p2_ord" and m > 6:
                        continue
                    eqs, nv, wit, meta = assemble_presentation(pres, crv, coset2, m, tgt_obj, is_pl)
                    res = run_msolve_cell(eqs, nv, int(crv["p"]), wit, timeout_sec=60.0, threads=8)
                    row = {
                        "panel": "t2_obligation_O1",
                        "curve": crv_label,
                        "p": crv["p"],
                        "m": m,
                        "t": 2,
                        "mode": mode_name,
                        "presentation": pres,
                        "pigeonhole_blocked_distinct": tgts["pigeonhole_blocked_distinct"],
                        "on_curve_in_coset": tgts["on_curve_count"],
                        **meta,
                        **res,
                    }
                    panel1_t2.append(row)
                    print(
                        f"  [t=2] {crv_label} m={m} {mode_name:20s} {pres:14s} -> "
                        f"D_max={res['solving_degree_max']} cols={res['max_cols']} "
                        f"unsat={res['is_unit_ideal_unsat']} ({res['wall_sec']:.2f}s)"
                    )

    # Panel 2: t = 3, m = 2..8 (Direct climb toward D(8, 3) across all 4 presentations!)
    print("[Track 16] Running Panel 2: t = 3, m = 2..8 climb toward D(8, 3)...")
    panel2_t3: List[Dict[str, object]] = []
    coset3_c1 = build_kummer_coset(curve1, 3, "p786433_t3")
    coset3_c2 = build_kummer_coset(curve2, 3, "p2_t3")
    stalled_pres: Dict[Tuple[str, str], bool] = {}

    for crv_label, crv, coset3 in (
        ("p786433_ord", curve1, coset3_c1),
        ("p2_ord", curve2, coset3_c2),
    ):
        max_m_for_curve = 8 if crv_label == "p786433_ord" else 5
        for m in range(2, max_m_for_curve + 1):
            tgts = sample_targets(crv, coset3, m, crv_label)
            modes = [("generic_unsat", tgts["generic_unsat"], False)]
            if tgts["planted"] is not None:
                modes.insert(0, ("planted_distinct_sat", tgts["planted"], True))
            for mode_name, tgt_obj, is_pl in modes:
                # At m >= 7, run generic_unsat and planted_distinct_sat with 75s guard
                t_cap = 45.0 if m <= 5 else (75.0 if m == 6 else 95.0)
                for pres in presentations:
                    if stalled_pres.get((crv_label, pres), False):
                        continue
                    eqs, nv, wit, meta = assemble_presentation(pres, crv, coset3, m, tgt_obj, is_pl)
                    res = run_msolve_cell(eqs, nv, int(crv["p"]), wit, timeout_sec=t_cap, threads=8)
                    if res["timed_out"]:
                        stalled_pres[(crv_label, pres)] = True
                    row = {
                        "panel": "t3_d83_climb",
                        "curve": crv_label,
                        "p": crv["p"],
                        "m": m,
                        "t": 3,
                        "mode": mode_name,
                        "presentation": pres,
                        "on_curve_in_coset": tgts["on_curve_count"],
                        **meta,
                        **res,
                    }
                    panel2_t3.append(row)
                    print(
                        f"  [t=3] {crv_label} m={m} {mode_name:20s} {pres:14s} -> "
                        f"D_max={res['solving_degree_max']} cols={res['max_cols']} "
                        f"timeout={res['timed_out']} ({res['wall_sec']:.2f}s)"
                    )

    # Panel 3: t-depth growth ladder (m in {2, 3, 4}, t = 2..9) — Tests Obligation O2 & t-growth
    print("[Track 16] Running Panel 3: Tower-depth t-growth ladder (m in {2, 3, 4}, t = 2..9)...")
    panel3_tgrowth: List[Dict[str, object]] = []
    stalled_t: Dict[Tuple[int, str], bool] = {}
    for m in (2, 3, 4):
        max_t = 10 if m == 2 else (8 if m == 3 else 6)
        for t in range(2, max_t + 1):
            coset_t = build_kummer_coset(curve1, t, f"tgrowth_m{m}_t{t}")
            tgts = sample_targets(curve1, coset_t, m, f"tgrowth_m{m}_t{t}")
            tgt_obj = tgts["planted"] if tgts["planted"] is not None else tgts["generic_unsat"]
            is_pl = tgts["planted"] is not None
            for pres in ("raw_chain", "rr_graeffe", "rrsub_graeffe"):
                if stalled_t.get((m, pres), False):
                    continue
                eqs, nv, wit, meta = assemble_presentation(pres, curve1, coset_t, m, tgt_obj, is_pl)
                res = run_msolve_cell(eqs, nv, int(curve1["p"]), wit, timeout_sec=45.0, threads=8)
                if res["timed_out"]:
                    stalled_t[(m, pres)] = True
                row = {
                    "panel": "t_depth_growth_O2",
                    "curve": "p786433_ord",
                    "p": curve1["p"],
                    "m": m,
                    "t": t,
                    "mode": "planted_distinct_sat" if is_pl else "generic_unsat",
                    "presentation": pres,
                    **meta,
                    **res,
                }
                panel3_tgrowth.append(row)
                print(
                    f"  [t-growth] m={m} t={t} {pres:14s} -> "
                    f"D_max={res['solving_degree_max']} cols={res['max_cols']} "
                    f"timeout={res['timed_out']} ({res['wall_sec']:.2f}s)"
                )

    summary = {
        "track": "Track 16 — PKM Kummer-Tower D(m, t) & Quasihomogeneous Hilbert Resolution",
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
        "hilbert_and_semiregular_table": hilbert_table,
        "panel1_t2_obligation_O1": panel1_t2,
        "panel2_t3_d83_climb": panel2_t3,
        "panel3_t_depth_growth": panel3_tgrowth,
        "total_elapsed_sec": round(time.perf_counter() - t_start, 2),
    }

    OUT_JSON.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"[Track 16] Wrote {OUT_JSON} in {summary['total_elapsed_sec']}s.")


if __name__ == "__main__":
    main()
