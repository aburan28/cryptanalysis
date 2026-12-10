#!/usr/bin/env python3
"""Explicit generalized-Jacobian r-torsion sections on a toy curve.

Curve: E/F_5 : y^2 = x^3 - x, identity O, modulus m[O].

Two models are built and compared:

  normalized model   J_m / k^*
      u in (1 + t F_5[[t]]) / (1 + t^m F_5[[t]]),   #kernel = 5^(m-1)
  extended model     J_m
      u in (F_5[[t]])^* / (1 + t^m F_5[[t]]),        #kernel = 4 * 5^(m-1)

Group law.  With t = x/y, Z = (0,0), T1 = (1,0), T2 = (-1,0),

    div(t) = O + Z - T1 - T2,
    D_P = P + Z - T1 - T2 = P - O + div(t),

and the class of D_P is (P, 1).  Adding D_P and D_Q and re-extracting the
class gives

    (P,u) + (Q,v) = (P+Q, u*v*h(P,Q)),

where h has constant term 1.  For P,Q,P+Q != O,

    h = (W - s t W - c t^3) / (W - x_R t^2),   W = x t^2 = y t^3,

with l = y - s x - c the line through P and Q and R = P+Q.  For P+Q = O the
multiplier is h = W - x_P t^2.  All series are truncated modulo t^m.  The
identity is (O, 1).

Canonical representative.  For x = (P,u) with u = 1 + u_1 t + ... we fix

    U_u = sum_{k=0}^{m-1} u_k (x/y)^k        (u_0 = 1)

and the divisor

    D(x) = P + Z - T1 - T2 + div(U_u).

It is a degree-0 divisor supported away from O and represents the class x.
The rule U_u is a deterministic lift of the truncated unit; it is our choice,
not a definition read from the unavailable source.

Zero divisor.  U_u = N / y^(m-1) with N = A(x) + y B(x).  A zero with y != 0
satisfies R(x) = A(x)^2 - (x^3 - x) B(x)^2 = 0.  Each distinct irreducible
factor g of R contributes a closed point of degree deg g exactly when
x^3 - x is a nonzero square modulo g; the sign of y is then fixed by N = 0.
The 2-torsion factors are rational and already occur in the fixed part.

Usage:
    python3 gj_section.py results.json
    python3 gj_section.py --check results.json
"""

import json
import random
import sys
from itertools import product

P = 5
A_COEFF = -1 % P
B_COEFF = 0


# --------------------------------------------------------------------------
# E(F_5)
# --------------------------------------------------------------------------
def inv(a):
    a %= P
    if a == 0:
        raise ZeroDivisionError
    return pow(a, P - 2, P)


class Point:
    __slots__ = ("x", "y")

    def __init__(self, x, y=None):
        self.x = x
        self.y = y

    def is_inf(self):
        return self.x is None

    def __eq__(self, other):
        return self.x == other.x and self.y == other.y

    def __hash__(self):
        return hash((self.x, self.y))

    def __repr__(self):
        return "O" if self.is_inf() else "(%d,%d)" % (self.x, self.y)


O = Point(None, None)


def neg(p):
    return p if p.is_inf() else Point(p.x, (-p.y) % P)


def add(p, q):
    if p.is_inf():
        return q
    if q.is_inf():
        return p
    if p.x == q.x and (p.y + q.y) % P == 0:
        return O
    if p == q:
        s = (3 * p.x * p.x + A_COEFF) * inv(2 * p.y) % P
    else:
        s = (q.y - p.y) * inv(q.x - p.x) % P
    xr = (s * s - p.x - q.x) % P
    yr = (s * (p.x - xr) - p.y) % P
    return Point(xr, yr)


def mul(k, p):
    r = O
    if k < 0:
        k, p = -k, neg(p)
    while k:
        if k & 1:
            r = add(r, p)
        p = add(p, p)
        k >>= 1
    return r


def all_points():
    pts = [O]
    for x in range(P):
        rhs = (x ** 3 + A_COEFF * x + B_COEFF) % P
        for y in range(P):
            if y * y % P == rhs:
                pts.append(Point(x, y))
    return pts


POINTS = all_points()
E_ORDER = len(POINTS)
Z, T1, T2 = Point(0, 0), Point(1, 0), Point((P - 1) % P, 0)


# --------------------------------------------------------------------------
# truncated series in t
# --------------------------------------------------------------------------
def series_mul(a, b, n):
    out = [0] * n
    for i, ai in enumerate(a[:n]):
        if ai:
            for j, bj in enumerate(b[:n - i]):
                out[i + j] = (out[i + j] + ai * bj) % P
    return out


def series_inv(a, n):
    out = [0] * n
    out[0] = inv(a[0])
    for k in range(1, n):
        s = sum(a[i] * out[k - i] for i in range(1, k + 1) if i < len(a)) % P
        out[k] = (-s * out[0]) % P
    return out


def W_series(n):
    """W(t) = x t^2 = y t^3 near O; W(0)=1, W^2 - W = t^4."""
    w = [0] * n
    if n:
        w[0] = 1
    for _ in range(n + 2):
        w2 = series_mul(w, w, n)
        nw = w2[:]
        if n > 4:
            nw[4] = (nw[4] - 1) % P
        if nw == w:
            break
        w = nw
    return w


# --------------------------------------------------------------------------
# group law on pairs (P, u), u mod t^m
# --------------------------------------------------------------------------
def one_series(m):
    u = [0] * m
    u[0] = 1
    return u


def unit_ok(u, m, extended):
    return len(u) == m and (u[0] != 0 if extended else u[0] == 1)


def multiplier_h(p, q, m):
    r = add(p, q)
    w = W_series(m)
    if p.is_inf() or q.is_inf():
        return one_series(m)
    if r.is_inf():
        h = w[:]
        if m > 2:
            h[2] = (h[2] - p.x) % P
        return h
    if p == q:
        s = (3 * p.x * p.x + A_COEFF) * inv(2 * p.y) % P
    else:
        s = (q.y - p.y) * inv(q.x - p.x) % P
    c = (p.y - s * p.x) % P
    num = w[:]
    sw = [0] + w[:-1]
    for i in range(m):
        num[i] = (num[i] - s * sw[i]) % P
    if m > 3:
        num[3] = (num[3] - c) % P
    den = w[:]
    if m > 2:
        den[2] = (den[2] - r.x) % P
    return series_mul(num, series_inv(den, m), m)


def gadd(e1, e2, m, extended=False):
    p, u = e1
    q, v = e2
    h = multiplier_h(p, q, m)
    return (add(p, q), series_mul(series_mul(u, v, m), h, m))


def gmul(k, e, m, extended=False):
    r = (O, one_series(m))
    if k < 0:
        k = -k
        e = (neg(e[0]), e[1])
    while k:
        if k & 1:
            r = gadd(r, e, m, extended)
        e = gadd(e, e, m, extended)
        k >>= 1
    return r


def units(m, extended):
    if extended:
        return [[c] + list(t) for c in range(1, P)
                for t in product(range(P), repeat=m - 1)]
    return [[1] + list(t) for t in product(range(P), repeat=m - 1)]


def group_elements(m, extended=False):
    return [(p, u) for p in POINTS for u in units(m, extended)]


def identity(m, extended=False):
    return (O, one_series(m))


# --------------------------------------------------------------------------
# polynomial arithmetic over F_5
# --------------------------------------------------------------------------
def ptrim(a):
    a = [x % P for x in a]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def padd(a, b):
    n = max(len(a), len(b))
    return ptrim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
                  for i in range(n)])


def pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                out[i + j] = (out[i + j] + ai * bj) % P
    return ptrim(out)


def pscale(a, c):
    return ptrim([c * x for x in a])


def pmono(k):
    a = [0] * (k + 1)
    a[k] = 1
    return a


def pdivmod(a, b):
    a = ptrim(a)
    b = ptrim(b)
    if len(b) == 1 and b[0] == 0:
        raise ZeroDivisionError
    q = [0] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
        f = a[-1] * inv(b[-1]) % P
        shift = len(a) - len(b)
        q[shift] = f
        for i in range(len(b)):
            a[i + shift] = (a[i + shift] - f * b[i]) % P
        a = ptrim(a)
    return ptrim(q), a


def pmod(a, m):
    return pdivmod(a, m)[1]


def pzero(a):
    return len(a) == 1 and a[0] == 0


def pconst(a):
    return len(a) == 1


def ppowmod(a, e, m):
    r = [1]
    a = pmod(a, m)
    while e:
        if e & 1:
            r = pmod(pmul(r, a), m)
        a = pmod(pmul(a, a), m)
        e >>= 1
    return r


def peval(a, x):
    r = 0
    for c in reversed(a):
        r = (r * x + c) % P
    return r


def irreducible_factors(R):
    """Distinct monic irreducible factors of R over F_5 (degree here <= 6)."""
    R = ptrim(R)
    if pzero(R) or pconst(R):
        return []
    lead = inv(R[-1])
    R = [(c * lead) % P for c in R]
    out = []
    maxd = len(R) - 1
    for deg in range(1, maxd // 2 + 1):
        for coeffs in product(range(P), repeat=deg):
            g = list(coeffs) + [1]
            if pzero(pdivmod(R, g)[1]):
                out.append(g)
                while True:
                    q, r = pdivmod(R, g)
                    if not pzero(r):
                        break
                    R = q
                if pconst(R):
                    break
        if pconst(R):
            break
    if len(R) > 1:
        out.append(R)
    return out


def irreducible_factors_with_multiplicity(R):
    """(factor, multiplicity) for the distinct monic irreducibles of R."""
    R = ptrim(R)
    if pzero(R) or pconst(R):
        return []
    lead = inv(R[-1])
    R = [(c * lead) % P for c in R]
    out = []
    maxd = len(R) - 1
    for deg in range(1, maxd // 2 + 1):
        for coeffs in product(range(P), repeat=deg):
            g = list(coeffs) + [1]
            mu = 0
            while True:
                q, r = pdivmod(R, g)
                if not pzero(r):
                    break
                R = q
                mu += 1
            if mu:
                out.append((g, mu))
            if pconst(R):
                break
        if pconst(R):
            break
    if len(R) > 1:
        out.append((R, 1))
    return out


def zero_multiplicity(u):
    """Total degree (with multiplicity) of the zero divisor of U_u."""
    A, B = U_polys(u)
    f = [0, -1 % P, 0, 1]
    R = padd(pmul(A, A), pscale(pmul(f, pmul(B, B)), -1))
    total = 0
    for g, mu in irreducible_factors_with_multiplicity(R):
        e = len(g) - 1
        if is_square_mod(f, g, e):
            total += e * mu
    return total


def is_square_mod(f, g, e):
    fm = pmod(f, g)
    if pzero(fm):
        return False
    r = ppowmod(fm, (P ** e - 1) // 2, g)
    return pconst(r) and r[0] == 1


# --------------------------------------------------------------------------
# canonical divisor representative
# --------------------------------------------------------------------------
def U_polys(u):
    """N = A(x) + y B(x) with U_u = N / y^(m-1), U_u = sum u_k (x/y)^k."""
    m = len(u)
    A, B = [0], [0]
    base = [0, -1 % P, 0, 1]  # x^3 - x
    for k in range(m):
        if u[k] == 0:
            continue
        e = m - 1 - k
        factor = [1]
        for _ in range(e // 2):
            factor = pmul(factor, base)
        term = pscale(pmul(pmono(k), factor), u[k])
        if e % 2 == 0:
            A = padd(A, term)
        else:
            B = padd(B, term)
    return ptrim(A), ptrim(B)


def zero_divisor_degrees(u):
    """Closed-point degrees in the zero part of div(U_u)."""
    A, B = U_polys(u)
    f = [0, -1 % P, 0, 1]
    R = padd(pmul(A, A), pscale(pmul(f, pmul(B, B)), -1))
    degrees = []
    for g in irreducible_factors(R):
        e = len(g) - 1
        if is_square_mod(f, g, e):
            if pzero(pmod(A, g)) and pzero(pmod(B, g)):
                degrees.extend([e, e])
            else:
                degrees.append(e)
    return sorted(degrees)


# --------------------------------------------------------------------------
# checks and census
# --------------------------------------------------------------------------
def check_group(m, extended):
    g = group_elements(m, extended)
    ident = identity(m, extended)
    for e in g:
        assert unit_ok(e[1], m, extended), (m, extended, e)
    for e in g[:: max(1, len(g) // 40)]:
        assert gadd(e, ident, m, extended) == e
        assert gadd(ident, e, m, extended) == e
        # inverse of (P,u) is (-P, (u*h(P,-P))^{-1})
        h = multiplier_h(e[0], neg(e[0]), m)
        v = series_inv(series_mul(e[1], h, m), m)
        inv_e = (neg(e[0]), v)
        assert gadd(e, inv_e, m, extended) == ident
        assert gadd(inv_e, e, m, extended) == ident
    rng = random.Random(20261209)
    for _ in range(150):
        a, b, c = (rng.choice(g) for _ in range(3))
        assert gadd(gadd(a, b, m, extended), c, m, extended) == \
               gadd(a, gadd(b, c, m, extended), m, extended)
        assert gadd(a, b, m, extended) == gadd(b, a, m, extended)
    return g


def torsion_count(m, r, extended):
    ident = identity(m, extended)
    return sum(1 for e in group_elements(m, extended)
               if gmul(r, e, m, extended) == ident)


def lifts(m, r, pt, extended=False):
    ident = identity(m, extended)
    return [(pt, u) for u in units(m, extended)
            if gmul(r, (pt, u), m, extended) == ident]


def run():
    out = {
        "curve": "y^2 = x^3 - x over F_5",
        "p": P,
        "E_order": E_ORDER,
        "points": [repr(p) for p in POINTS],
        "models": {
            "normalized": "u in (1+t)/(1+t^m); kernel order 5^(m-1)",
            "extended": "u in units/(1+t^m); kernel order 4*5^(m-1)",
        },
    }

    structure = {}
    for m in (1, 2, 3, 4):
        row = {}
        for extended, name in ((False, "normalized"), (True, "extended")):
            g = check_group(m, extended)
            expected = E_ORDER * (P ** (m - 1)) * ((P - 1) if extended else 1)
            row[name] = {
                "order": len(g),
                "expected_order": expected,
                "order_ok": len(g) == expected,
                "torsion_counts": {str(r): torsion_count(m, r, extended)
                                   for r in (2, 3, 4)},
            }
        structure[str(m)] = row
    out["group_structure"] = structure

    # exact r-torsion reference counts on E
    e_tors = {str(r): sum(1 for p in POINTS if mul(r, p).is_inf())
              for r in (2, 3, 4)}
    out["E_torsion_counts"] = e_tors
    out["mu_r_counts"] = {str(r): sum(1 for c in range(1, P)
                                     if pow(c, r, P) == 1)
                          for r in (2, 3, 4)}

    # canonical sections, normalized model
    sections = {}
    for m in (2, 3, 4):
        rows = []
        for r in (2, 3, 4):
            for pt in POINTS:
                if not mul(r, pt).is_inf():
                    continue
                ls = lifts(m, r, pt, extended=False)
                assert len(ls) == 1, (m, r, pt, len(ls))
                u = ls[0][1]
                degs = zero_divisor_degrees(u)
                full = sorted(degs + ([1] if not pt.is_inf() else []))
                rows.append({
                    "m": m, "r": r, "P": repr(pt), "u": u,
                    "lift_count": len(ls),
                    "zero_degrees": degs,
                    "representative_max_degree": max(full) if full else 0,
                })
        sections[str(m)] = rows
    out["normalized_section"] = sections

    # independent identity: the zero divisor of U_u has degree 2*deg(P_u)
    checked = 0
    for m in (2, 3, 4):
        for tail in product(range(P), repeat=m - 1):
            u = [1] + list(tail)
            d = max(k for k in range(len(u)) if u[k] != 0)
            assert zero_multiplicity(u) == 2 * d, (m, u, zero_multiplicity(u), 2 * d)
            checked += 1
    out["zero_multiplicity_identity"] = {
        "statement": "deg(div_0(U_u)) = 2*deg(P_u) for every enumerated unit",
        "units_checked": checked,
        "ok": True,
    }

    # full kernel census for the same representative rule
    census = {}
    for m in (2, 3, 4):
        hist = {}
        for tail in product(range(P), repeat=m - 1):
            u = [1] + list(tail)
            degs = zero_divisor_degrees(u)
            maxd = max(degs) if degs else 0
            hist[maxd] = hist.get(maxd, 0) + 1
        total = sum(hist.values())
        census[str(m)] = {
            "count": total,
            "max_degree_histogram": {str(k): hist[k] for k in sorted(hist)},
            "B_smooth_counts": {
                str(b): sum(v for k, v in hist.items() if k <= b)
                for b in (1, 2, 3, 4)
            },
        }
    out["kernel_census"] = census

    # a few explicit non-rational examples
    examples = {}
    for m in (2, 3, 4):
        for tail in product(range(P), repeat=m - 1):
            u = [1] + list(tail)
            degs = zero_divisor_degrees(u)
            key = max(degs) if degs else 0
            if key > 1 and str(key) not in examples:
                examples[str(key)] = {"m": m, "u": u, "zero_degrees": degs}
    out["nonrational_examples"] = examples
    return out


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    target = args[0] if args else "results.json"
    res = run()
    with open(target, "w") as fh:
        json.dump(res, fh, indent=2, sort_keys=True)
        fh.write("\n")
    if "--check" in sys.argv:
        print("checks passed")
    print(json.dumps({
        "E_torsion": res["E_torsion_counts"],
        "mu_r": res["mu_r_counts"],
        "structure": {
            m: {k: (v["order"], v["torsion_counts"])
                for k, v in row.items()}
            for m, row in res["group_structure"].items()
        },
        "kernel_census": res["kernel_census"],
        "nonrational_examples": res["nonrational_examples"],
    }, indent=1, sort_keys=True))
