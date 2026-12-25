#!/usr/bin/env python3
"""Track B: Decisive msolve study of uncollapsed m >= 5 oriented Riemann-Roch norm elimination.

Strictly obeys workspace ECDLP research rules (ecdlp-index-calculus-only.md):
  1. Ordinary non-special curves only: programmatically asserts p prime, n = #E(F_p) prime,
     n != p (non-anomalous), t_E = p + 1 - n != 0 mod p (non-supersingular),
     Delta(E) != 0 mod p, j(E) != 0, 1728 mod p, and MOV embedding degree > 24.
  2. Pure Index Calculus only: Kummer algebraic factor base V_t = alpha * mu_{2^t},
     polynomial elimination via msolve F4, zero BSGS / Pollard rho / kangaroo / MITM.

Tests 6 uncollapsed m >= 5 presentations (zero Theta(B - m) cofactor polynomial) across
m in {5, 6, 7}, t in {2, 3, 4, 5}:
  - Arm B0 (`PKM_Chained_S3`): frozen IC baseline (uncollapsed Kummer tower + S_3 tree).
  - Arm B1 (`Slot_RR_DirectVieta`): explicit leaf Kummer towers + (m-1)-var RR norm U_theta(X)
    matched directly to (-1)^{m-k} e_{m-k}(x_1..x_m) (max_input_deg = m; 4 free vars at m=5).
  - Arm B1e (`Slot_RR_4Free_ElimTop`, m=6): eliminates b_1 = (a_3^2 + r_x + e_1)/2 so m=6 also
    uses only 4 free RR variables (fitting MAX_XFREE = 4 in native Rust f4_fp_tower_radix).
  - Arm B2a (`Slot_RR_BalancedVietaQuad`): explicit leaf Kummer towers + RR norm U_theta(X) +
    Balanced Binary Vieta Merge Tree (max_input_deg = 2).
  - Arm B2b (`Slot_RR_KummerNewtonQuad`, t >= 3): explicit leaf Kummer towers + RR norm U_theta(X)
    + Kummer-reduced Newton power sums (P_1, P_2, P_4 linear; P_3, P_5, P_6 quadratic; max_input_deg = 2).
  - Arm B3 (`Sym_RR_GraeffeChain`): step-uncollapsed S_m Graeffe root-squaring chain on U_theta(X)
    (max_input_deg = 2; tests predicted m! fat-pullback multiplicity at (Z - 1)^m vs Horner's qdim = 1).
  - Arm B4 (`Sym_RR_HornerQuad`): step-uncollapsed S_m Euclidean repeated-squaring remainder chain
    mod U_theta(X) with quotient-free quadratic Horner reduction (max_input_deg = 2, qdim = 1 per
    regular decomposition), including the parity-switched even m = 6 monic-B formulation.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import re
import resource
import subprocess
import sys
import tempfile
import time
from typing import Any, Optional


OUT_DIR = Path(__file__).resolve().parent
DATA_DIR = OUT_DIR / "data"
LOGS_DIR = OUT_DIR / "logs"
MSOLVE_BIN = Path("/opt/homebrew/bin/msolve")


# ---------------------------------------------------------------------------
# Basic number theory & ordinary-curve hygiene checks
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
        s += 1
        d //= 2
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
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


def inv_mod(a: int, p: int) -> int:
    a %= p
    if a == 0:
        raise ZeroDivisionError("inverse of 0")
    return pow(a, p - 2, p)


def tonelli_shanks(n: int, p: int) -> int | None:
    n %= p
    if n == 0:
        return 0
    if pow(n, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(n, q, p)
    r = pow(n, (q + 1) // 2, p)
    while t != 1:
        i = 1
        t2i = (t * t) % p
        while t2i != 1:
            t2i = (t2i * t2i) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    return min(r, p - r)


Point = Optional[tuple[int, int]]


class OrdinaryPrimeCurve:
    def __init__(self, name: str, p: int, a: int, b: int, n: int) -> None:
        self.name = name
        self.p = p
        self.a = a % p
        self.b = b % p
        self.n = n
        self._assert_ordinary_non_special()
        self.g = self._deterministic_generator()

    def _assert_ordinary_non_special(self) -> None:
        p, a, b, n = self.p, self.a, self.b, self.n
        assert is_prime(p), f"p={p} is not prime"
        assert is_prime(n), f"n={n} is not prime"
        assert n != p, f"anomalous curve excluded (#E = p = {p})"
        trace_frob = p + 1 - n
        assert trace_frob % p != 0, f"supersingular curve excluded (t = {trace_frob})"
        assert abs(trace_frob) <= 2 * math.isqrt(p) + 1, "Hasse bound violated"
        disc = (-16 * (4 * pow(a, 3, p) + 27 * pow(b, 2, p))) % p
        assert disc != 0, "singular curve (Delta == 0)"
        j_inv = (-1728 * pow(4 * a, 3, p) * inv_mod(disc, p)) % p
        assert j_inv != 0, "excluded special curve j == 0"
        assert j_inv != (1728 % p), "excluded special curve j == 1728"
        for k in range(1, 25):
            assert pow(p, k, n) != 1, f"low embedding degree k={k} excluded"
        self.disc = disc
        self.j_inv = j_inv
        self.trace = trace_frob

    def on_curve(self, pt: Point) -> bool:
        if pt is None:
            return True
        x, y = pt
        return (y * y - (x * x * x + self.a * x + self.b)) % self.p == 0

    def neg(self, pt: Point) -> Point:
        if pt is None:
            return None
        x, y = pt
        return (x, (-y) % self.p)

    def add(self, p1: Point, p2: Point) -> Point:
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
            lam = ((3 * x1 * x1 + self.a) * inv_mod(2 * y1, p)) % p
        else:
            lam = ((y2 - y1) * inv_mod(x2 - x1, p)) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)

    def mul(self, k: int, pt: Point) -> Point:
        k %= self.n
        res: Point = None
        acc = pt
        while k > 0:
            if k & 1:
                res = self.add(res, acc)
            acc = self.add(acc, acc)
            k >>= 1
        return res

    def lift_x(self, x: int) -> Point:
        rhs = (x * x * x + self.a * x + self.b) % self.p
        y = tonelli_shanks(rhs, self.p)
        if y is None:
            return None
        return (x % self.p, y)

    def _deterministic_generator(self) -> tuple[int, int]:
        for x in range(1, self.p):
            pt = self.lift_x(x)
            if pt is not None:
                assert self.on_curve(pt)
                assert self.mul(self.n, pt) is None, f"[n]P != O at x={x}"
                return pt
        raise RuntimeError("no point found")


def primitive_two_power_root(p: int, t: int) -> int:
    assert (p - 1) % (1 << t) == 0, f"2^{t} does not divide p-1"
    e = (p - 1) >> t
    for h in range(2, p):
        z = pow(h, e, p)
        if pow(z, 1 << (t - 1), p) != 1:
            return z
    raise RuntimeError("no root of unity")


# ---------------------------------------------------------------------------
# Sparse multivariate polynomial helper over F_p
# Monomial = tuple of (var_idx, exp) sorted by var_idx, with exp > 0
# ---------------------------------------------------------------------------

Mono = tuple[tuple[int, int], ...]
Poly = dict[Mono, int]


def p_const(c: int, p: int) -> Poly:
    c %= p
    return {(): c} if c else {}


def p_var(idx: int, p: int) -> Poly:
    return {((idx, 1),): 1 % p}


def p_add(a: Poly, b: Poly, p: int) -> Poly:
    out = dict(a)
    for m, v in b.items():
        nv = (out.get(m, 0) + v) % p
        if nv:
            out[m] = nv
        else:
            out.pop(m, None)
    return out


def p_sub(a: Poly, b: Poly, p: int) -> Poly:
    out = dict(a)
    for m, v in b.items():
        nv = (out.get(m, 0) - v) % p
        if nv:
            out[m] = nv
        else:
            out.pop(m, None)
    return out


def p_scale(a: Poly, c: int, p: int) -> Poly:
    c %= p
    if c == 0 or not a:
        return {}
    return {m: (v * c) % p for m, v in a.items()}


def mono_mul(m1: Mono, m2: Mono) -> Mono:
    d: dict[int, int] = {}
    for idx, e in m1:
        d[idx] = d.get(idx, 0) + e
    for idx, e in m2:
        d[idx] = d.get(idx, 0) + e
    return tuple(sorted((k, v) for k, v in d.items() if v))


def p_mul(a: Poly, b: Poly, p: int) -> Poly:
    if not a or not b:
        return {}
    out: dict[Mono, int] = {}
    for m1, v1 in a.items():
        for m2, v2 in b.items():
            mm = mono_mul(m1, m2)
            nv = (out.get(mm, 0) + v1 * v2) % p
            if nv:
                out[mm] = nv
            else:
                out.pop(mm, None)
    return out


def p_deg(a: Poly) -> int:
    if not a:
        return 0
    return max(sum(e for _, e in m) for m in a)


def p_eval(a: Poly, env: list[int], p: int) -> int:
    acc = 0
    for m, v in a.items():
        term = v
        for idx, e in m:
            term = (term * pow(env[idx], e, p)) % p
        acc = (acc + term) % p
    return acc


def p_to_msolve(a: Poly, names: list[str], p: int) -> str:
    if not a:
        return "0"
    # Deterministic DRL-like term print
    items = sorted(a.items(), key=lambda kv: (-sum(e for _, e in kv[0]), kv[0]))
    parts: list[str] = []
    for m, coeff in items:
        c = coeff % p
        if not m:
            parts.append(str(c))
            continue
        factors = []
        for idx, e in m:
            factors.append(names[idx] if e == 1 else f"{names[idx]}^{e}")
        mon_str = "*".join(factors)
        if c == 1:
            parts.append(mon_str)
        else:
            parts.append(f"{c}*{mon_str}")
    return " + ".join(parts)


# ---------------------------------------------------------------------------
# Linear solver over F_p for exact RR witness interpolation
# ---------------------------------------------------------------------------

def solve_linear_fp(mat: list[list[int]], rhs: list[int], p: int) -> list[int]:
    n = len(rhs)
    m = len(mat[0])
    assert n == m, f"expected square {n}x{m}"
    aug = [[x % p for x in row] + [rhs[i] % p] for i, row in enumerate(mat)]
    for col in range(n):
        piv = next((r for r in range(col, n) if aug[r][col] != 0), None)
        if piv is None:
            raise ValueError("singular RR interpolation matrix")
        aug[col], aug[piv] = aug[piv], aug[col]
        inv_p = inv_mod(aug[col][col], p)
        aug[col] = [(v * inv_p) % p for v in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                aug[r] = [(aug[r][c] - fac * aug[col][c]) % p for c in range(n + 1)]
    return [aug[i][n] for i in range(n)]


def poly_from_roots_fp(roots: list[int], p: int) -> list[int]:
    """Return [U_0, U_1, ..., U_m] with U_m = 1 for prod(X - r)."""
    coeffs = [1]
    for r in roots:
        nxt = [0] * (len(coeffs) + 1)
        for i, c in enumerate(coeffs):
            nxt[i] = (nxt[i] - c * r) % p
            nxt[i + 1] = (nxt[i + 1] + c) % p
        coeffs = nxt
    return coeffs


# ---------------------------------------------------------------------------
# Oriented Riemann-Roch Norm U_theta(X) = X^m + sum_{k=0}^{m-1} U_k(theta) X^k
# Works uniformly for BOTH odd m = 2h - 1 and even m = 2d!
# ---------------------------------------------------------------------------

def build_rr_norm_polynomials(
    curve: OrdinaryPrimeCurve,
    m: int,
    target: tuple[int, int],
    var_alloc: list[str],
) -> tuple[list[int], list[Poly]]:
    """Allocate (m-1) RR variables theta and return (theta_indices, [U_0(theta), ..., U_{m-1}(theta)])."""
    p = curve.p
    rx, ry = target
    theta_idxs: list[int] = []

    if m % 2 == 1:
        # Odd m = 2h - 1: A(X) = X^h + sum_{i=0}^{h-1} a_i X^i (monic), C(X) = sum_{k=0}^{h-2} c_k X^k
        # Vanishing at -R = (rx, -ry): A(rx) - ry*C(rx) = 0 => a_0 = ry*C(rx) - rx^h - sum_{i=1}^{h-1} a_i rx^i
        h = (m + 1) // 2
        a_polys: list[Poly] = [p_const(0, p)] * (h + 1)
        a_polys[h] = p_const(1, p)
        for i in range(1, h):
            idx = len(var_alloc)
            var_alloc.append(f"a{i}")
            theta_idxs.append(idx)
            a_polys[i] = p_var(idx, p)
        c_polys: list[Poly] = []
        for k in range(h - 1):
            idx = len(var_alloc)
            var_alloc.append(f"c{k}")
            theta_idxs.append(idx)
            c_polys.append(p_var(idx, p))

        # a_0(theta)
        a0 = p_const((-pow(rx, h, p)) % p, p)
        for i in range(1, h):
            a0 = p_sub(a0, p_scale(a_polys[i], pow(rx, i, p), p), p)
        for k in range(h - 1):
            a0 = p_add(a0, p_scale(c_polys[k], (ry * pow(rx, k, p)) % p, p), p)
        a_polys[0] = a0

        # N(X) = A(X)^2 - (X^3 + a*X + b) * C(X)^2 of exact degree 2h = m + 1
        n_coeffs: list[Poly] = [p_const(0, p) for _ in range(m + 2)]
        for i in range(h + 1):
            for j in range(h + 1):
                n_coeffs[i + j] = p_add(n_coeffs[i + j], p_mul(a_polys[i], a_polys[j], p), p)
        f_coeffs = [curve.b, curve.a, 0, 1]
        c2_coeffs: list[Poly] = [p_const(0, p) for _ in range(max(1, 2 * h - 3))]
        for i in range(h - 1):
            for j in range(h - 1):
                c2_coeffs[i + j] = p_add(c2_coeffs[i + j], p_mul(c_polys[i], c_polys[j], p), p)
        for d_f, fc in enumerate(f_coeffs):
            if fc == 0:
                continue
            for d_c, cp in enumerate(c2_coeffs):
                if cp:
                    n_coeffs[d_f + d_c] = p_sub(n_coeffs[d_f + d_c], p_scale(cp, fc, p), p)
    else:
        # Even m = 2d: B(X) = X^{d-1} + sum_{k=0}^{d-2} b_k X^k (monic, pole order of Y*B is 3 + 2(d-1) = 2d+1 = m+1)
        # A(X) = sum_{i=0}^d a_i X^i (unnormalized, pole order <= 2d = m)
        # Vanishing at -R = (rx, -ry): A(rx) - ry*B(rx) = 0 => a_0 = ry*B(rx) - sum_{i=1}^d a_i rx^i
        # Sign-flipped monic norm: N(X) = (X^3 + a*X + b)*B(X)^2 - A(X)^2 = +X^{m+1} + ...
        d = m // 2
        a_polys = [p_const(0, p)] * (d + 1)
        for i in range(1, d + 1):
            idx = len(var_alloc)
            var_alloc.append(f"a{i}")
            theta_idxs.append(idx)
            a_polys[i] = p_var(idx, p)
        b_polys: list[Poly] = [p_const(0, p)] * d
        b_polys[d - 1] = p_const(1, p)
        for k in range(d - 1):
            idx = len(var_alloc)
            var_alloc.append(f"b{k}")
            theta_idxs.append(idx)
            b_polys[k] = p_var(idx, p)

        a0 = p_scale(b_polys[d - 1], (ry * pow(rx, d - 1, p)) % p, p)
        for k in range(d - 1):
            a0 = p_add(a0, p_scale(b_polys[k], (ry * pow(rx, k, p)) % p, p), p)
        for i in range(1, d + 1):
            a0 = p_sub(a0, p_scale(a_polys[i], pow(rx, i, p), p), p)
        a_polys[0] = a0

        n_coeffs = [p_const(0, p) for _ in range(m + 2)]
        f_coeffs = [curve.b, curve.a, 0, 1]
        b2_coeffs: list[Poly] = [p_const(0, p) for _ in range(2 * d - 1)]
        for i in range(d):
            for j in range(d):
                b2_coeffs[i + j] = p_add(b2_coeffs[i + j], p_mul(b_polys[i], b_polys[j], p), p)
        for d_f, fc in enumerate(f_coeffs):
            if fc == 0:
                continue
            for d_b, bp in enumerate(b2_coeffs):
                if bp:
                    n_coeffs[d_f + d_b] = p_add(n_coeffs[d_f + d_b], p_scale(bp, fc, p), p)
        for i in range(d + 1):
            for j in range(d + 1):
                n_coeffs[i + j] = p_sub(n_coeffs[i + j], p_mul(a_polys[i], a_polys[j], p), p)

    # Exact synthetic division U(X) = N(X) / (X - rx)
    u_coeffs: list[Poly] = [p_const(0, p) for _ in range(m + 1)]
    u_coeffs[m] = n_coeffs[m + 1]
    assert u_coeffs[m] == p_const(1, p), "top norm coeff must be +1"
    for k in range(m - 1, -1, -1):
        u_coeffs[k] = p_add(n_coeffs[k + 1], p_scale(u_coeffs[k + 1], rx, p), p)
    rem_zero = p_add(n_coeffs[0], p_scale(u_coeffs[0], rx, p), p)
    assert not rem_zero, f"synthetic division remainder at rx={rx} is non-zero: {rem_zero}"
    return theta_idxs, u_coeffs[:m]


def interpolate_rr_theta_witness(
    curve: OrdinaryPrimeCurve,
    m: int,
    pts: list[tuple[int, int]],
    target: tuple[int, int],
) -> list[int]:
    """Compute exact planted theta values in the exact order allocated by build_rr_norm_polynomials."""
    p = curve.p
    rx, ry = target
    assert len(pts) == m
    if m % 2 == 1:
        h = (m + 1) // 2
        # Unknowns for linear solve: [a_0, a_1..a_{h-1}, c_0..c_{h-2}] (size 2h - 1 = m)
        mat: list[list[int]] = []
        rhs: list[int] = []
        for x, y in pts:
            row = [pow(x, i, p) for i in range(h)] + [(y * pow(x, k, p)) % p for k in range(h - 1)]
            mat.append(row)
            rhs.append((-pow(x, h, p)) % p)
        sol = solve_linear_fp(mat, rhs, p)
        a0 = sol[0]
        a_rest = sol[1:h]
        c_rest = sol[h:]
        # Abel-Jacobi check at -R = (rx, -ry)
        val_neg_r = (pow(rx, h, p) + a0 + sum(a_rest[i - 1] * pow(rx, i, p) for i in range(1, h))
                     - sum(c_rest[k] * ry * pow(rx, k, p) for k in range(h - 1))) % p
        assert val_neg_r == 0, f"Abel-Jacobi vanishing at -R failed: {val_neg_r}"
        return a_rest + c_rest
    else:
        d = m // 2
        # Unknowns for linear solve: [a_0, a_1..a_d, b_0..b_{d-2}] (size (d+1)+(d-1) = 2d = m)
        mat = []
        rhs = []
        for x, y in pts:
            row = [pow(x, i, p) for i in range(d + 1)] + [(y * pow(x, k, p)) % p for k in range(d - 1)]
            mat.append(row)
            rhs.append((-y * pow(x, d - 1, p)) % p)
        sol = solve_linear_fp(mat, rhs, p)
        a0 = sol[0]
        a_rest = sol[1 : d + 1]
        b_rest = sol[d + 1 :]
        val_neg_r = (a0 + sum(a_rest[i - 1] * pow(rx, i, p) for i in range(1, d + 1))
                     - ry * (pow(rx, d - 1, p) + sum(b_rest[k] * pow(rx, k, p) for k in range(d - 1)))) % p
        assert val_neg_r == 0, f"Abel-Jacobi vanishing at -R (even m) failed: {val_neg_r}"
        return a_rest + b_rest


# ---------------------------------------------------------------------------
# Six Uncollapsed Builders (Arms B0, B1, B1e, B2a, B2b, B3, B4)
# ---------------------------------------------------------------------------

def semaev_s3_poly(x1: Poly, x2: Poly, x3: Poly, a: int, b: int, p: int) -> Poly:
    """S_3(x1, x2, x3) = (x1*x2 + x1*x3 + x2*x3 - a)^2 - 4*(x1 + x2 + x3)*(x1*x2*x3 + b)."""
    x1x2 = p_mul(x1, x2, p)
    x1x3 = p_mul(x1, x3, p)
    x2x3 = p_mul(x2, x3, p)
    sym2_minus_a = p_sub(p_add(p_add(x1x2, x1x3, p), x2x3, p), p_const(a, p), p)
    lhs = p_mul(sym2_minus_a, sym2_minus_a, p)
    sym1 = p_add(p_add(x1, x2, p), x3, p)
    sym3_plus_b = p_add(p_mul(x1x2, x3, p), p_const(b, p), p)
    rhs = p_scale(p_mul(sym1, sym3_plus_b, p), 4, p)
    return p_sub(lhs, rhs, p)


def alloc_kummer_slot_towers(
    m: int,
    t: int,
    alpha: int,
    p: int,
    names: list[str],
) -> tuple[list[list[int]], list[Poly], list[Poly]]:
    """Allocate m*t Kummer tower vars y_{i,l} (x_i = alpha*y_{i,0}), return (idxs, x_polys, tower_eqs)."""
    slot_idxs: list[list[int]] = []
    x_polys: list[Poly] = []
    eqs: list[Poly] = []
    for i in range(m):
        row = []
        for l in range(t):
            idx = len(names)
            names.append(f"y{i}_{l}")
            row.append(idx)
        slot_idxs.append(row)
        x_polys.append(p_scale(p_var(row[0], p), alpha, p))
        for l in range(t - 1):
            yv = p_var(row[l], p)
            eqs.append(p_sub(p_mul(yv, yv, p), p_var(row[l + 1], p), p))
        ytop = p_var(row[t - 1], p)
        eqs.append(p_sub(p_mul(ytop, ytop, p), p_const(1, p), p))
    return slot_idxs, x_polys, eqs


def witness_kummer_slots(xs: list[int], t: int, alpha: int, p: int) -> list[int]:
    inv_a = inv_mod(alpha, p)
    vals: list[int] = []
    for x in xs:
        y = (x * inv_a) % p
        for _ in range(t):
            vals.append(y)
            y = (y * y) % p
        assert y == 1, "x not in Kummer coset alpha*mu_{2^t}"
    return vals


def build_arm_b0_pkm_chained_s3(
    curve: OrdinaryPrimeCurve,
    m: int,
    t: int,
    alpha: int,
    target: tuple[int, int],
    planted_pts: list[tuple[int, int]] | None,
) -> tuple[list[str], list[Poly], list[int] | None]:
    p = curve.p
    names: list[str] = []
    # Intermediate chain abscissa variables s_1 .. s_{m-2}
    s_idxs = []
    for k in range(m - 2):
        idx = len(names)
        names.append(f"s{k + 1}")
        s_idxs.append(idx)
    _, x_polys, tower_eqs = alloc_kummer_slot_towers(m, t, alpha, p, names)

    eqs: list[Poly] = []
    # S_3(x_0, x_1, s_1) = 0, S_3(s_1, x_2, s_2) = 0, ..., S_3(s_{m-2}, x_{m-1}, r_x) = 0
    eqs.append(semaev_s3_poly(x_polys[0], x_polys[1], p_var(s_idxs[0], p), curve.a, curve.b, p))
    for k in range(1, m - 2):
        eqs.append(semaev_s3_poly(p_var(s_idxs[k - 1], p), x_polys[k + 1], p_var(s_idxs[k], p), curve.a, curve.b, p))
    eqs.append(semaev_s3_poly(p_var(s_idxs[m - 3], p), x_polys[m - 1], p_const(target[0], p), curve.a, curve.b, p))
    eqs.extend(tower_eqs)

    wit: list[int] | None = None
    if planted_pts is not None:
        acc = curve.add(planted_pts[0], planted_pts[1])
        s_vals = []
        for k in range(m - 2):
            assert acc is not None
            s_vals.append(acc[0])
            if k + 2 < m - 1:
                acc = curve.add(acc, planted_pts[k + 2])
        wit = s_vals + witness_kummer_slots([pt[0] for pt in planted_pts], t, alpha, p)
    return names, eqs, wit


def elem_sym_polys(xs: list[Poly], p: int) -> list[Poly]:
    """Return [1, e_1, e_2, ..., e_m] for xs."""
    es: list[Poly] = [p_const(1, p)]
    for x in xs:
        nxt = [p_const(0, p) for _ in range(len(es) + 1)]
        for k, ek in enumerate(es):
            nxt[k] = p_add(nxt[k], ek, p)
            nxt[k + 1] = p_add(nxt[k + 1], p_mul(ek, x, p), p)
        es = nxt
    return es


def build_arm_b1_slot_rr_direct(
    curve: OrdinaryPrimeCurve,
    m: int,
    t: int,
    alpha: int,
    target: tuple[int, int],
    planted_pts: list[tuple[int, int]] | None,
) -> tuple[list[str], list[Poly], list[int] | None]:
    p = curve.p
    names: list[str] = []
    _, u_polys = build_rr_norm_polynomials(curve, m, target, names)
    _, x_polys, tower_eqs = alloc_kummer_slot_towers(m, t, alpha, p, names)
    es = elem_sym_polys(x_polys, p)
    eqs: list[Poly] = []
    for k in range(m):
        # U_k(theta) - (-1)^{m-k} e_{m-k} = 0
        sign = 1 if (m - k) % 2 == 0 else p - 1
        eqs.append(p_sub(u_polys[k], p_scale(es[m - k], sign, p), p))
    eqs.extend(tower_eqs)

    wit = None
    if planted_pts is not None:
        theta_vals = interpolate_rr_theta_witness(curve, m, planted_pts, target)
        wit = theta_vals + witness_kummer_slots([pt[0] for pt in planted_pts], t, alpha, p)
    return names, eqs, wit


def build_arm_b1e_slot_rr_4free_m6(
    curve: OrdinaryPrimeCurve,
    t: int,
    alpha: int,
    target: tuple[int, int],
    planted_pts: list[tuple[int, int]] | None,
) -> tuple[list[str], list[Poly], list[int] | None]:
    """m = 6 with top linear RR var b_1 eliminated via U_5 = 2*b_1 - a_3^2 + r_x = -e_1 => 4 free vars."""
    p = curve.p
    rx, ry = target
    inv2 = inv_mod(2, p)
    names: list[str] = []
    # 4 free RR vars: a1, a2, a3, b0
    idx_a1, idx_a2, idx_a3, idx_b0 = 0, 1, 2, 3
    names.extend(["a1", "a2", "a3", "b0"])
    _, x_polys, tower_eqs = alloc_kummer_slot_towers(6, t, alpha, p, names)
    es = elem_sym_polys(x_polys, p)

    a1, a2, a3, b0 = p_var(idx_a1, p), p_var(idx_a2, p), p_var(idx_a3, p), p_var(idx_b0, p)
    # 2*b_1 - a_3^2 + r_x = -e_1  =>  b_1 = (a_3^2 - r_x - e_1) / 2
    b1 = p_scale(p_sub(p_sub(p_mul(a3, a3, p), p_const(rx, p), p), es[1], p), inv2, p)
    b_polys = [b0, b1, p_const(1, p)]
    a0 = p_add(
        p_add(p_const((ry * rx * rx) % p, p), p_scale(b1, (ry * rx) % p, p), p),
        p_scale(b0, ry, p),
        p,
    )
    for i, ap in ((1, a1), (2, a2), (3, a3)):
        a0 = p_sub(a0, p_scale(ap, pow(rx, i, p), p), p)
    a_polys = [a0, a1, a2, a3]

    n_coeffs = [p_const(0, p) for _ in range(8)]
    f_coeffs = [curve.b, curve.a, 0, 1]
    b2_coeffs = [p_const(0, p) for _ in range(5)]
    for i in range(3):
        for j in range(3):
            b2_coeffs[i + j] = p_add(b2_coeffs[i + j], p_mul(b_polys[i], b_polys[j], p), p)
    for d_f, fc in enumerate(f_coeffs):
        if fc == 0:
            continue
        for d_b, bp in enumerate(b2_coeffs):
            if bp:
                n_coeffs[d_f + d_b] = p_add(n_coeffs[d_f + d_b], p_scale(bp, fc, p), p)
    for i in range(4):
        for j in range(4):
            n_coeffs[i + j] = p_sub(n_coeffs[i + j], p_mul(a_polys[i], a_polys[j], p), p)

    u_coeffs = [p_const(0, p) for _ in range(7)]
    u_coeffs[6] = n_coeffs[7]
    for k in range(5, -1, -1):
        u_coeffs[k] = p_add(n_coeffs[k + 1], p_scale(u_coeffs[k + 1], rx, p), p)
    # Note U_5 + e_1 == 0 is satisfied identically by definition of b_1!
    assert not p_add(u_coeffs[5], es[1], p), "U_5 + e_1 must vanish identically"
    eqs: list[Poly] = []
    for k in range(5):
        sign = 1 if (6 - k) % 2 == 0 else p - 1
        eqs.append(p_sub(u_coeffs[k], p_scale(es[6 - k], sign, p), p))
    eqs.extend(tower_eqs)

    wit = None
    if planted_pts is not None:
        full_theta = interpolate_rr_theta_witness(curve, 6, planted_pts, target)
        # full_theta is [a1, a2, a3, b0, b1]
        wit = full_theta[:4] + witness_kummer_slots([pt[0] for pt in planted_pts], t, alpha, p)
    return names, eqs, wit


def build_vieta_subtree(
    xs: list[Poly],
    xs_val: list[int] | None,
    p: int,
    names: list[str],
    eqs: list[Poly],
    wit_aux: list[int],
    tag: str,
) -> list[Poly]:
    """Return monic polynomial coeffs [c_0, c_1, ..., c_k=1] for prod_{x in xs}(X - x) using ONLY deg <= 2."""
    k = len(xs)
    if k == 1:
        return [p_scale(xs[0], p - 1, p), p_const(1, p)]
    if k == 2:
        # (X - x0)(X - x1) = X^2 - (x0 + x1)X + p01
        idx_p = len(names)
        names.append(f"vp_{tag}")
        eqs.append(p_sub(p_var(idx_p, p), p_mul(xs[0], xs[1], p), p))
        if xs_val is not None:
            wit_aux.append((xs_val[0] * xs_val[1]) % p)
        c1 = p_scale(p_add(xs[0], xs[1], p), p - 1, p)
        return [p_var(idx_p, p), c1, p_const(1, p)]
    mid = (k + 1) // 2
    left = build_vieta_subtree(xs[:mid], xs_val[:mid] if xs_val else None, p, names, eqs, wit_aux, tag + "L")
    right = build_vieta_subtree(xs[mid:], xs_val[mid:] if xs_val else None, p, names, eqs, wit_aux, tag + "R")
    # Multiply left (deg a) and right (deg b): every product left[i]*right[j] has deg <= 2 because
    # each factor has deg 0 at top, deg 1 (linear sum) at k-1, and deg 1 (single aux var) at <= k-2!
    # Wait: linear * linear has deg 2, linear * var has deg 2, var * var has deg 2!
    # Allocate single aux vars for coeffs 0 .. k-2 so parent merges stay deg <= 2!
    prod_vals = poly_from_roots_fp(xs_val, p) if xs_val is not None else None
    out: list[Poly] = [p_const(0, p) for _ in range(k + 1)]
    out[k] = p_const(1, p)
    out[k - 1] = p_scale(es_sum(xs, p), p - 1, p)
    for deg_idx in range(k - 2, -1, -1):
        conv = p_const(0, p)
        for i, lp in enumerate(left):
            j = deg_idx - i
            if 0 <= j < len(right):
                conv = p_add(conv, p_mul(lp, right[j], p), p)
        assert p_deg(conv) <= 2, f"unexpected degree > 2 in Vieta subtree: {p_deg(conv)}"
        v_idx = len(names)
        names.append(f"vq_{tag}_{deg_idx}")
        eqs.append(p_sub(p_var(v_idx, p), conv, p))
        if prod_vals is not None:
            wit_aux.append(prod_vals[deg_idx])
        out[deg_idx] = p_var(v_idx, p)
    return out


def es_sum(xs: list[Poly], p: int) -> Poly:
    acc = p_const(0, p)
    for x in xs:
        acc = p_add(acc, x, p)
    return acc


def build_arm_b2a_balanced_vieta_quad(
    curve: OrdinaryPrimeCurve,
    m: int,
    t: int,
    alpha: int,
    target: tuple[int, int],
    planted_pts: list[tuple[int, int]] | None,
) -> tuple[list[str], list[Poly], list[int] | None]:
    """Balanced Binary Vieta Merge Tree coupled to U_theta(X): EVERY generator has degree <= 2!"""
    p = curve.p
    names: list[str] = []
    _, u_polys = build_rr_norm_polynomials(curve, m, target, names)
    _, x_polys, tower_eqs = alloc_kummer_slot_towers(m, t, alpha, p, names)

    eqs: list[Poly] = []
    wit_aux: list[int] = []
    xs_val = [pt[0] for pt in planted_pts] if planted_pts is not None else None
    mid = (m + 1) // 2  # (3,2) for 5, (3,3) or (4,2) -> (3,3) for 6, (4,3) for 7
    left = build_vieta_subtree(x_polys[:mid], xs_val[:mid] if xs_val else None, p, names, eqs, wit_aux, "L")
    right = build_vieta_subtree(x_polys[mid:], xs_val[mid:] if xs_val else None, p, names, eqs, wit_aux, "R")

    # Top merge directly against U_k(theta) with ZERO top-level merge variables!
    for k in range(m):
        conv = p_const(0, p)
        for i, lp in enumerate(left):
            j = k - i
            if 0 <= j < len(right):
                conv = p_add(conv, p_mul(lp, right[j], p), p)
        eq = p_sub(u_polys[k], conv, p)
        assert p_deg(eq) <= 2, f"top merge deg {p_deg(eq)} > 2 at k={k}"
        eqs.append(eq)
    eqs.extend(tower_eqs)

    wit = None
    if planted_pts is not None:
        theta_vals = interpolate_rr_theta_witness(curve, m, planted_pts, target)
        wit = theta_vals + witness_kummer_slots(xs_val, t, alpha, p) + wit_aux
    return names, eqs, wit


def build_arm_b2b_kummer_newton_quad(
    curve: OrdinaryPrimeCurve,
    m: int,
    t: int,
    alpha: int,
    target: tuple[int, int],
    planted_pts: list[tuple[int, int]] | None,
) -> tuple[list[str], list[Poly], list[int] | None]:
    """Kummer-reduced Newton power sums (t >= 3): P_1, P_2, P_4 linear; P_3, P_5, P_6 quad; max deg = 2!"""
    assert t >= 3, "Kummer Newton power-sum popcount<=2 reduction requires t >= 3"
    p = curve.p
    names: list[str] = []
    _, u_polys = build_rr_norm_polynomials(curve, m, target, names)
    slot_idxs, _, tower_eqs = alloc_kummer_slot_towers(m, t, alpha, p, names)

    eqs: list[Poly] = []
    wit_aux: list[int] = []
    xs_val = [pt[0] for pt in planted_pts] if planted_pts is not None else None

    # Alias u_0 .. u_{m-1} = U_k(theta) (deg 2) so u_r * P_j is deg 2!
    u_vars: list[Poly] = []
    u_vals = poly_from_roots_fp(xs_val, p) if xs_val is not None else None
    for k in range(m):
        idx_u = len(names)
        names.append(f"uk{k}")
        eqs.append(p_sub(p_var(idx_u, p), u_polys[k], p))
        u_vars.append(p_var(idx_u, p))
        if u_vals is not None:
            wit_aux.append(u_vals[k])
    u_vars.append(p_const(1, p))  # u_m = 1

    # Power sums P_1 .. P_m in Kummer tower coordinates y_{i,0}, y_{i,1}, y_{i,2}:
    # If m == 7, P_7 = alpha^7 * sum y_{i,0}*y_{i,1}*y_{i,2} needs per-slot wire w_i = y_{i,0}*y_{i,1}
    w01_idxs: list[int] = []
    if m >= 7:
        for i in range(m):
            wi = len(names)
            names.append(f"w01_{i}")
            y0 = p_var(slot_idxs[i][0], p)
            y1 = p_var(slot_idxs[i][1], p)
            eqs.append(p_sub(p_var(wi, p), p_mul(y0, y1, p), p))
            w01_idxs.append(wi)
            if xs_val is not None:
                inv_a = inv_mod(alpha, p)
                yv0 = (xs_val[i] * inv_a) % p
                yv1 = (yv0 * yv0) % p
                wit_aux.append((yv0 * yv1) % p)

    p_exprs: dict[int, Poly] = {}
    for k in range(1, m + 1):
        ak = pow(alpha, k, p)
        s_poly = p_const(0, p)
        for i in range(m):
            if k == 1:
                term = p_var(slot_idxs[i][0], p)
            elif k == 2:
                term = p_var(slot_idxs[i][1], p)
            elif k == 3:
                term = p_mul(p_var(slot_idxs[i][0], p), p_var(slot_idxs[i][1], p), p)
            elif k == 4:
                term = p_var(slot_idxs[i][2], p)
            elif k == 5:
                term = p_mul(p_var(slot_idxs[i][0], p), p_var(slot_idxs[i][2], p), p)
            elif k == 6:
                term = p_mul(p_var(slot_idxs[i][1], p), p_var(slot_idxs[i][2], p), p)
            elif k == 7:
                term = p_mul(p_var(w01_idxs[i], p), p_var(slot_idxs[i][2], p), p)
            else:
                raise ValueError(f"unsupported k={k}")
            s_poly = p_add(s_poly, term, p)
        s_poly = p_scale(s_poly, ak, p)
        if p_deg(s_poly) == 1:
            p_exprs[k] = s_poly
        else:
            assert p_deg(s_poly) == 2
            pk_idx = len(names)
            names.append(f"pk{k}")
            eqs.append(p_sub(p_var(pk_idx, p), s_poly, p))
            p_exprs[k] = p_var(pk_idx, p)
            if xs_val is not None:
                wit_aux.append(sum(pow(x, k, p) for x in xs_val) % p)

    # Newton identities for monic U(X) = sum_{r=0}^m u_r X^r = prod(X - x_i):
    # sum_{j=1}^k u_{m - k + j} * P_j + k * u_{m - k} = 0  for k = 1 .. m
    for k in range(1, m + 1):
        acc = p_scale(u_vars[m - k], k, p)
        for j in range(1, k + 1):
            acc = p_add(acc, p_mul(u_vars[m - k + j], p_exprs[j], p), p)
        assert p_deg(acc) <= 2, f"Newton eq deg {p_deg(acc)} > 2"
        eqs.append(acc)
    eqs.extend(tower_eqs)

    wit = None
    if planted_pts is not None:
        theta_vals = interpolate_rr_theta_witness(curve, m, planted_pts, target)
        wit = theta_vals + witness_kummer_slots(xs_val, t, alpha, p) + wit_aux
    return names, eqs, wit


def build_arm_b3_sym_rr_graeffe_chain(
    curve: OrdinaryPrimeCurve,
    m: int,
    t: int,
    alpha: int,
    target: tuple[int, int],
    planted_pts: list[tuple[int, int]] | None,
) -> tuple[list[str], list[Poly], list[int] | None]:
    """Step-uncollapsed S_m Graeffe root-squaring chain on W^(0)(Z) = alpha^{-m} U_theta(alpha*Z).
    Every equation has degree <= 2! Tests the etale/fat-pullback multiplicity m! at (Z - 1)^m."""
    p = curve.p
    inv_a = inv_mod(alpha, p)
    names: list[str] = []
    _, u_polys = build_rr_norm_polynomials(curve, m, target, names)

    # Layer l = 0..t-1 elementary symmetric variables e_{l,1} .. e_{l,m} where
    # W^(l)(Z) = Z^m - e_{l,1} Z^{m-1} + e_{l,2} Z^{m-2} - ... + (-1)^m e_{l,m}
    e_layers: list[list[Poly]] = []
    for l in range(t):
        row = [p_const(1, p)]
        for k in range(1, m + 1):
            idx = len(names)
            names.append(f"g{l}_{k}")
            row.append(p_var(idx, p))
        e_layers.append(row)
    # Top layer l = t is fixed to (Z - 1)^m: e_{t,k} = C(m, k)
    top_layer = [p_const(math.comb(m, k), p) for k in range(m + 1)]
    e_layers.append(top_layer)

    eqs: list[Poly] = []
    # Link l = 0 to U_theta: U_{m-k}(theta) = (-1)^k * alpha^k * e_{0,k}
    for k in range(1, m + 1):
        scale = pow(alpha, k, p) if k % 2 == 0 else (-pow(alpha, k, p)) % p
        eqs.append(p_sub(u_polys[m - k], p_scale(e_layers[0][k], scale, p), p))

    # Graeffe step l -> l + 1:
    # e_{l+1, k} = e_{l, k}^2 + 2 * sum_{j >= 1} (-1)^j * e_{l, k - j} * e_{l, k + j}
    for l in range(t):
        cur = e_layers[l]
        nxt = e_layers[l + 1]
        for k in range(1, m + 1):
            rhs = p_mul(cur[k], cur[k], p)
            j = 1
            while k - j >= 0 and k + j <= m:
                prod_jk = p_mul(cur[k - j], cur[k + j], p)
                coeff = (p - 2) if (j % 2 == 1) else 2
                rhs = p_add(rhs, p_scale(prod_jk, coeff, p), p)
                j += 1
            eq = p_sub(nxt[k], rhs, p)
            assert p_deg(eq) <= 2
            eqs.append(eq)

    wit = None
    if planted_pts is not None:
        theta_vals = interpolate_rr_theta_witness(curve, m, planted_pts, target)
        roots_l = [(pt[0] * inv_a) % p for pt in planted_pts]
        g_vals: list[int] = []
        for l in range(t):
            coeffs_l = poly_from_roots_fp(roots_l, p)  # [c_0 .. c_m]
            for k in range(1, m + 1):
                sign = 1 if k % 2 == 0 else p - 1
                g_vals.append((coeffs_l[m - k] * sign) % p)
            roots_l = [(r * r) % p for r in roots_l]
        assert all(r == 1 for r in roots_l)
        wit = theta_vals + g_vals
    return names, eqs, wit


def poly_mod_monic_fp(dividend: list[int], monic_u: list[int], p: int) -> list[int]:
    """Return remainder of dividend(X) mod monic_u(X) of length m = deg(monic_u)."""
    m = len(monic_u) - 1
    assert monic_u[m] == 1
    rem = list(dividend)
    while len(rem) < m:
        rem.append(0)
    for deg in range(len(rem) - 1, m - 1, -1):
        lead = rem[deg] % p
        if lead != 0:
            shift = deg - m
            for k in range(m):
                rem[shift + k] = (rem[shift + k] - lead * monic_u[k]) % p
        rem[deg] = 0
    return [x % p for x in rem[:m]]


def build_arm_b4_sym_rr_horner_quad(
    curve: OrdinaryPrimeCurve,
    m: int,
    t: int,
    alpha: int,
    target: tuple[int, int],
    planted_pts: list[tuple[int, int]] | None,
) -> tuple[list[str], list[Poly], list[int] | None]:
    """Step-uncollapsed S_m Euclidean repeated-squaring remainder chain mod U_theta(X)
    with quotient-free quadratic Horner carries (max_input_deg = 2, qdim = 1, works for m=5,6,7!)."""
    p = curve.p
    c_coset = pow(alpha, 1 << t, p)  # V_t = {x : x^{2^t} = alpha^{2^t}}
    names: list[str] = []
    _, u_polys = build_rr_norm_polynomials(curve, m, target, names)

    eqs: list[Poly] = []
    wit_aux: list[int] = []
    xs_val = [pt[0] for pt in planted_pts] if planted_pts is not None else None
    u_num = poly_from_roots_fp(xs_val, p) if xs_val is not None else None

    # Alias v_k = -U_k(theta) so X^m == sum_{k=0}^{m-1} v_k X^k (mod U_theta), deg(def) <= 2!
    v_polys: list[Poly] = []
    for k in range(m):
        idx_v = len(names)
        names.append(f"vk{k}")
        neg_uk = p_scale(u_polys[k], p - 1, p)
        eqs.append(p_sub(p_var(idx_v, p), neg_uk, p))
        v_polys.append(p_var(idx_v, p))
        if u_num is not None:
            wit_aux.append((-u_num[k]) % p)

    def reduce_poly_mod_u_quad(
        raw_coeffs: list[Poly],
        raw_vals: list[int] | None,
        step_tag: str,
    ) -> tuple[list[Poly], list[int] | None]:
        """Reduce polynomial sum_{d=0}^D raw_coeffs[d] X^d modulo X^m - sum v_k X^k using ONLY deg <= 2!"""
        cur = list(raw_coeffs)
        cur_vals = list(raw_vals) if raw_vals is not None else None
        while len(cur) < m:
            cur.append(p_const(0, p))
            if cur_vals is not None:
                cur_vals.append(0)
        for d in range(len(cur) - 1, m - 1, -1):
            top_p = cur[d]
            if not top_p:
                continue
            # Ensure top_p has degree <= 1 before multiplying by v_k (deg 1) so top_p * v_k has deg <= 2!
            if p_deg(top_p) >= 2:
                c_idx = len(names)
                names.append(f"hc_{step_tag}_{d}")
                assert p_deg(top_p) <= 2
                eqs.append(p_sub(p_var(c_idx, p), top_p, p))
                top_var = p_var(c_idx, p)
                if cur_vals is not None:
                    wit_aux.append(cur_vals[d] % p)
            else:
                top_var = top_p
            shift = d - m
            for k in range(m):
                cur[shift + k] = p_add(cur[shift + k], p_mul(top_var, v_polys[k], p), p)
                if cur_vals is not None and u_num is not None:
                    cur_vals[shift + k] = (cur_vals[shift + k] + cur_vals[d] * ((-u_num[k]) % p)) % p
            cur[d] = p_const(0, p)
            if cur_vals is not None:
                cur_vals[d] = 0
        return cur[:m], (cur_vals[:m] if cur_vals is not None else None)

    # Public prefix while 2^j < m: R_j(X) = X^{2^j}
    # Start at smallest j0 >= 1 with 2^{j0} >= m (j0 = 2 for t=2? Wait: for m in {5,6,7}, 2^2 = 4 < m!
    # Wait: if t == 2 (2^t = 4 < m), X^4 - c_coset has degree 4 < m so NO m distinct roots can exist in V_2 (|V_2|=4 < 5)!)
    assert (1 << t) >= m, f"|V_t| = {1 << t} < m = {m}: cannot have {m} distinct roots"
    j0 = 1
    while (1 << j0) < m:
        j0 += 1

    # At j = j0 (e.g. j0 = 3, 2^3 = 8 >= m): reduce X^{2^{j0}} mod U_theta
    init_deg = 1 << j0
    raw_j0 = [p_const(0, p) for _ in range(init_deg + 1)]
    raw_j0[init_deg] = p_const(1, p)
    raw_j0_vals = ([0] * init_deg + [1]) if u_num is not None else None
    rem_exprs, rem_vals = reduce_poly_mod_u_quad(raw_j0, raw_j0_vals, f"j{j0}")

    for j in range(j0, t):
        # Materialize R_j(X) = sum_{k=0}^{m-1} r_{j,k} X^k as linear variables so R_j(X)^2 has deg 2!
        r_vars: list[Poly] = []
        for k in range(m):
            r_idx = len(names)
            names.append(f"r{j}_{k}")
            assert p_deg(rem_exprs[k]) <= 2
            eqs.append(p_sub(p_var(r_idx, p), rem_exprs[k], p))
            r_vars.append(p_var(r_idx, p))
            if rem_vals is not None:
                wit_aux.append(rem_vals[k] % p)

        # Square R_j(X)^2 (deg 2m - 2, each coeff quadratic in r_{j,*})
        sq_coeffs = [p_const(0, p) for _ in range(2 * m - 1)]
        for a_i in range(m):
            for b_i in range(m):
                sq_coeffs[a_i + b_i] = p_add(sq_coeffs[a_i + b_i], p_mul(r_vars[a_i], r_vars[b_i], p), p)
        sq_vals: list[int] | None = None
        if rem_vals is not None:
            sq_vals = [0] * (2 * m - 1)
            for a_i in range(m):
                for b_i in range(m):
                    sq_vals[a_i + b_i] = (sq_vals[a_i + b_i] + rem_vals[a_i] * rem_vals[b_i]) % p
        rem_exprs, rem_vals = reduce_poly_mod_u_quad(sq_coeffs, sq_vals, f"j{j + 1}")

    # Final condition at j = t: R_t(X) == c_coset (i.e. rem_exprs[0] == c_coset, rem_exprs[1..m-1] == 0)
    if rem_vals is not None:
        assert rem_vals[0] % p == c_coset and all(v % p == 0 for v in rem_vals[1:]), (
            f"Horner remainder mismatch on planted witness: {rem_vals} vs {c_coset}"
        )
    eqs.append(p_sub(rem_exprs[0], p_const(c_coset, p), p))
    for k in range(1, m):
        eqs.append(rem_exprs[k])
    assert all(p_deg(eq) <= 2 for eq in eqs), "Sym_RR_HornerQuad must have max_input_deg == 2"

    wit = None
    if planted_pts is not None:
        theta_vals = interpolate_rr_theta_witness(curve, m, planted_pts, target)
        wit = theta_vals + wit_aux
    return names, eqs, wit


# ---------------------------------------------------------------------------
# msolve execution & log parser
# ---------------------------------------------------------------------------

ROUND_RE = re.compile(
    r"^\s*(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s*x\s*(\d+)\s+([0-9.]+)%\s+(\d+)\s+new\s+(\d+)\s+zero"
)
MAX_MAT_RE = re.compile(r"max\.\s+matrix\s+data\s+(\d+)\s*x\s*(\d+)\s*\(([0-9.]+)%\)")
DEG_IDEAL_RE = re.compile(r"degree\s+of\s+ideal\s+(\d+)")
DEG_ELIM_RE = re.compile(r"deg\.\s+elim\.\s+pol\.\s+(\d+)")
DEG_SQFR_RE = re.compile(r"deg\.\s+sqfr\.\s+elim\.\s+pol\.\s+(\d+)")


def parse_msolve_verbose(stderr_text: str, out_text: str) -> dict[str, Any]:
    step_degs: list[int] = []
    new_degs: list[int] = []
    max_rows = 0
    max_cols = 0
    max_area = 0
    widest_str = "0x0"
    for line in stderr_text.splitlines():
        m_rd = ROUND_RE.match(line)
        if m_rd:
            d = int(m_rd.group(1))
            r, c = int(m_rd.group(4)), int(m_rd.group(5))
            n_new = int(m_rd.group(7))
            step_degs.append(d)
            if n_new > 0:
                new_degs.append(d)
            if r * c >= max_area:
                max_area = r * c
                max_rows, max_cols = r, c
                widest_str = f"{r}x{c}"
    m_mm = MAX_MAT_RE.search(stderr_text)
    if m_mm:
        r, c = int(m_mm.group(1)), int(m_mm.group(2))
        if r * c >= max_area:
            max_rows, max_cols = r, c
            widest_str = f"{r}x{c}"

    deg_ideal_m = DEG_IDEAL_RE.search(stderr_text)
    deg_elim_m = DEG_ELIM_RE.search(stderr_text)
    deg_sqfr_m = DEG_SQFR_RE.search(stderr_text)
    qdim = int(deg_ideal_m.group(1)) if deg_ideal_m else None
    deg_elim = int(deg_elim_m.group(1)) if deg_elim_m else None
    deg_sqfr = int(deg_sqfr_m.group(1)) if deg_sqfr_m else None

    out_strip = out_text.strip()
    if out_strip.startswith("[-1]") or "\n[1]:" in out_strip or out_strip.endswith("[1]:"):
        verdict = "unsat"
        qdim = 0
    elif out_strip.startswith("[0"):
        verdict = "sat"
    elif out_strip.startswith("#Leading ideal data"):
        verdict = "gb_leading_ideal"
    elif out_strip.startswith("[1") or out_strip.startswith("[2"):
        verdict = "positive_dim"
    elif out_strip:
        verdict = "gb_computed"
    else:
        verdict = "empty"

    return {
        "verdict": verdict,
        "max_step_degree": max(step_degs) if step_degs else None,
        "max_new_degree": max(new_degs) if new_degs else None,
        "num_f4_rounds": len(step_degs),
        "widest_matrix": widest_str,
        "max_rows": max_rows,
        "max_cols": max_cols,
        "qdim": qdim,
        "deg_elim_poly": deg_elim,
        "deg_sqfr_elim_poly": deg_sqfr,
    }


def run_msolve_cell(
    cell_id: str,
    names: list[str],
    eqs: list[Poly],
    p: int,
    witness: list[int] | None,
    timeout_s: float = 90.0,
    gb_only: bool = False,
) -> dict[str, Any]:
    # Mandatory algebraic exactness gate before invoking msolve!
    if witness is not None:
        assert len(witness) == len(names), f"{cell_id}: witness len {len(witness)} != nvars {len(names)}"
        for idx_e, eq in enumerate(eqs):
            val = p_eval(eq, witness, p)
            assert val == 0, f"{cell_id}: equation {idx_e} evaluated to {val} != 0 on planted witness!"

    LOGS_DIR.mkdir(parents=True, exist_ok=True)
    in_path = LOGS_DIR / f"{cell_id}.ms"
    out_path = LOGS_DIR / f"{cell_id}.out"
    err_path = LOGS_DIR / f"{cell_id}.err"

    poly_lines = [p_to_msolve(eq, names, p) for eq in eqs if eq]
    content = ",".join(names) + "\n" + str(p) + "\n" + ",\n".join(poly_lines) + "\n"
    in_path.write_text(content, encoding="utf-8")

    cmd = [str(MSOLVE_BIN), "-t", "2", "-v", "2"]
    if gb_only:
        cmd.extend(["-g", "1"])
    cmd.extend(["-f", str(in_path), "-o", str(out_path)])

    t0 = time.perf_counter()
    timed_out = False
    try:
        proc = subprocess.run(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            timeout=timeout_s,
            check=False,
            text=True,
        )
        wall_s = time.perf_counter() - t0
        stderr_text = proc.stderr + "\n" + proc.stdout
        rc = proc.returncode
    except subprocess.TimeoutExpired as exc:
        wall_s = time.perf_counter() - t0
        timed_out = True
        stderr_text = ((exc.stderr or b"").decode("utf-8", errors="replace") if isinstance(exc.stderr, bytes) else (exc.stderr or ""))
        rc = -9

    err_path.write_text(stderr_text, encoding="utf-8")
    out_text = out_path.read_text(encoding="utf-8") if out_path.is_file() else ""
    parsed = parse_msolve_verbose(stderr_text, out_text)

    # Clean large .ms/.out files to save disk, keeping compact .err summary tail
    if in_path.is_file() and in_path.stat().st_size > 200_000:
        in_path.unlink()
    if out_path.is_file() and out_path.stat().st_size > 200_000:
        out_path.unlink()

    return {
        "cell_id": cell_id,
        "p": p,
        "nvars": len(names),
        "neqs": len(poly_lines),
        "max_input_deg": max((p_deg(eq) for eq in eqs), default=0),
        "total_terms": sum(len(eq) for eq in eqs),
        "gb_only": gb_only,
        "timed_out": timed_out,
        "returncode": rc,
        "wall_s": round(wall_s, 4),
        **parsed,
    }


def select_kummer_coset_and_targets(
    curve: OrdinaryPrimeCurve,
    m: int,
    t: int,
) -> tuple[int, list[tuple[int, int]], tuple[int, int], tuple[int, int]]:
    """Deterministically select smallest alpha >= 1 giving >= m + 3 lifted points in alpha*mu_{2^t},
    a valid planted sum R_sat = P_1 + ... + P_m, and a generic subgroup target R_generic = [k]G."""
    p = curve.p
    zeta = primitive_two_power_root(p, t)
    for alpha in range(1, p):
        xs = sorted({(alpha * pow(zeta, k, p)) % p for k in range(1 << t)})
        lifted = [curve.lift_x(x) for x in xs]
        pts_avail = [pt for pt in lifted if pt is not None and pt[1] != 0]
        if len(pts_avail) < m + 2:
            continue
        # Pick deterministic m-tuple with non-degenerate partial sums and R_sat not in V_t
        xs_set = set(xs)
        for comb in itertools.combinations(pts_avail, m):
            pts = list(comb)
            acc: Point = pts[0]
            ok = True
            for nxt in pts[1:]:
                if acc is None or acc[0] == nxt[0]:
                    ok = False
                    break
                acc = curve.add(acc, nxt)
            if not ok or acc is None or acc[0] in xs_set or acc[1] == 0:
                continue
            r_sat = acc
            # Pick deterministic subgroup target [k]G with x not in xs_set
            for scalar in range(137, 137 + 200):
                r_gen = curve.mul(scalar, curve.g)
                if r_gen is not None and r_gen[0] not in xs_set and r_gen[0] != r_sat[0] and r_gen[1] != 0:
                    return alpha, pts, r_sat, r_gen
    raise RuntimeError(f"no suitable Kummer coset found for p={p}, m={m}, t={t}")


def main() -> None:
    assert MSOLVE_BIN.is_file(), f"missing {MSOLVE_BIN}"
    DATA_DIR.mkdir(parents=True, exist_ok=True)

    # Pre-certified strictly ordinary j != 0, 1728 prime-order curves
    c65537 = OrdinaryPrimeCurve("Fp65537_ord", 65537, 1, 154, 65167)
    c786433 = OrdinaryPrimeCurve("Fp786433_ord", 786433, 30199, 186446, 784919)

    print(
        f"[Curve Hygiene OK] {c65537.name}: p={c65537.p}, n={c65537.n}, j={c65537.j_inv}, Delta={c65537.disc}; "
        f"{c786433.name}: p={c786433.p}, n={c786433.n}, j={c786433.j_inv}, Delta={c786433.disc}",
        flush=True,
    )

    records: list[dict[str, Any]] = []

    # Sweep 1: Slot-Uncollapsed & Graeffe vs Horner at t = 3 (and t = 2 where applicable for slot arms)
    # Note: for distinct m roots in V_t, we need 2^t >= m, so t >= 3 for m in {5, 6, 7}!
    # Wait: for Slot arms (where repeated slots could algebraically occur unless distinct), planted distinct
    # witnesses exist starting at t = 3 (|V_3| = 8 >= 7, or t = 4 if ~half lift on E(F_p)!).
    # Notice on E(F_p), ~1/2 of V_t lifts to E(F_p), so at t = 3 (|V_3| = 8) an appropriate coset alpha*mu_8
    # can lift 7 or 8 points on E(F_65537)! Let's check t in {3, 4, 5}!

    for curve in (c65537, c786433):
        p = curve.p
        for m in (5, 6, 7):
            t_list = [3, 4, 5] if p == 65537 else [3, 4]
            for t in t_list:
                try:
                    alpha, pts, r_sat, r_gen = select_kummer_coset_and_targets(curve, m, t)
                except RuntimeError as exc:
                    print(f"[SKIP] p={p} m={m} t={t}: {exc}", flush=True)
                    continue

                # Determine arms to run at (p, m, t)
                arms_to_run: list[tuple[str, bool]] = []
                if t == 3 and p == 65537:
                    # Full head-to-head across ALL arms at t = 3!
                    arms_to_run.extend([
                        ("B0_PKM_Chained_S3", True),
                        ("B1_Slot_RR_DirectVieta", True),
                        ("B2a_Slot_RR_BalancedVietaQuad", True),
                        ("B2b_Slot_RR_KummerNewtonQuad", True),
                        ("B3_Sym_RR_GraeffeChain", False),
                        ("B4_Sym_RR_HornerQuad", False),
                    ])
                    if m == 6:
                        arms_to_run.append(("B1e_Slot_RR_4Free_ElimTop", True))
                elif t == 3 and p == 786433:
                    # Characteristic/field-size invariance cross-check at p = 786433!
                    arms_to_run.extend([
                        ("B2a_Slot_RR_BalancedVietaQuad", True),
                        ("B3_Sym_RR_GraeffeChain", False),
                        ("B4_Sym_RR_HornerQuad", False),
                    ])
                elif t == 4:
                    # Scaling step t = 3 -> 4
                    arms_to_run.append(("B4_Sym_RR_HornerQuad", False))
                    if p == 65537 and m in (5, 6):
                        arms_to_run.append(("B3_Sym_RR_GraeffeChain", True))
                        arms_to_run.append(("B2a_Slot_RR_BalancedVietaQuad", True))
                elif t == 5 and p == 65537:
                    # Scaling step t = 4 -> 5 on Sym_RR_HornerQuad (m = 5, 6, 7)
                    arms_to_run.append(("B4_Sym_RR_HornerQuad", True))

                for arm_name, gb_only in arms_to_run:
                    for kind, target_pt, pl_pts in (
                        ("planted", r_sat, pts),
                        ("generic", r_gen, None),
                    ):
                        # At t >= 4 on heavy slot arms, run generic UNSAT (-g 0) first; skip planted if generic times out
                        if t >= 4 and arm_name != "B4_Sym_RR_HornerQuad" and kind == "planted":
                            continue
                        if arm_name == "B0_PKM_Chained_S3":
                            names, eqs, wit = build_arm_b0_pkm_chained_s3(curve, m, t, alpha, target_pt, pl_pts)
                        elif arm_name == "B1_Slot_RR_DirectVieta":
                            names, eqs, wit = build_arm_b1_slot_rr_direct(curve, m, t, alpha, target_pt, pl_pts)
                        elif arm_name == "B1e_Slot_RR_4Free_ElimTop":
                            names, eqs, wit = build_arm_b1e_slot_rr_4free_m6(curve, t, alpha, target_pt, pl_pts)
                        elif arm_name == "B2a_Slot_RR_BalancedVietaQuad":
                            names, eqs, wit = build_arm_b2a_balanced_vieta_quad(curve, m, t, alpha, target_pt, pl_pts)
                        elif arm_name == "B2b_Slot_RR_KummerNewtonQuad":
                            names, eqs, wit = build_arm_b2b_kummer_newton_quad(curve, m, t, alpha, target_pt, pl_pts)
                        elif arm_name == "B3_Sym_RR_GraeffeChain":
                            names, eqs, wit = build_arm_b3_sym_rr_graeffe_chain(curve, m, t, alpha, target_pt, pl_pts)
                        elif arm_name == "B4_Sym_RR_HornerQuad":
                            names, eqs, wit = build_arm_b4_sym_rr_horner_quad(curve, m, t, alpha, target_pt, pl_pts)
                        else:
                            raise ValueError(arm_name)

                        use_gb_only = gb_only and (kind == "planted")
                        timeout_s = 75.0 if t <= 4 else 120.0
                        cid = f"p{p}_m{m}_t{t}_{arm_name}_{kind}"
                        rec = run_msolve_cell(cid, names, eqs, p, wit, timeout_s=timeout_s, gb_only=use_gb_only)
                        rec.update({
                            "curve": curve.name,
                            "j_inv": curve.j_inv,
                            "m": m,
                            "t": t,
                            "alpha": alpha,
                            "arm": arm_name,
                            "kind": kind,
                        })
                        records.append(rec)
                        print(
                            f"[{cid}] nvars={rec['nvars']} deg_in={rec['max_input_deg']} -> "
                            f"status={rec['verdict']}{'(TIMEOUT)' if rec['timed_out'] else ''} "
                            f"D={rec['max_step_degree']} mat={rec['widest_matrix']} "
                            f"qdim={rec['qdim']} wall={rec['wall_s']}s",
                            flush=True,
                        )

    # Save complete JSON + SHA-256 receipt
    out_json = DATA_DIR / "uncollapsed_rr_norm_msolve_20261205.json"
    payload = {
        "schema": "prime-ic.uncollapsed-rr-norm-audit/v1",
        "date": "2026-12-05",
        "standing": "measured-unverified",
        "curves": [
            {"name": c65537.name, "p": c65537.p, "a": c65537.a, "b": c65537.b, "n": c65537.n, "j_inv": c65537.j_inv, "disc": c65537.disc},
            {"name": c786433.name, "p": c786433.p, "a": c786433.a, "b": c786433.b, "n": c786433.n, "j_inv": c786433.j_inv, "disc": c786433.disc},
        ],
        "bars_crypto5222": {
            "5": {"s_star": 2.0, "sigma_star_ml": 0.0794, "max_dD_dt": 0.397},
            "6": {"s_star": 2.5, "sigma_star_ml": 0.0842, "max_dD_dt": 0.505},
            "7": {"s_star": 3.0, "sigma_star_ml": 0.0876, "max_dD_dt": 0.613},
        },
        "records": records,
    }
    raw_bytes = json.dumps(payload, indent=2, sort_keys=True).encode("utf-8")
    out_json.write_bytes(raw_bytes)
    sha = hashlib.sha256(raw_bytes).hexdigest()
    (DATA_DIR / "SHA256SUMS.txt").write_text(f"{sha}  uncollapsed_rr_norm_msolve_20261205.json\n", encoding="utf-8")
    print(f"\n[DONE] Wrote {len(records)} records to {out_json} (sha256={sha})", flush=True)


if __name__ == "__main__":
    main()
