"""L-polynomials, the transfer criterion and the existence filter.

Algorithms:

* A23 -- Honda-Tate Weil-polynomial enumeration of dimension g-1 cofactors.
* A24 -- divisibility test: does L_E(T) = 1 - tT + pT^2 divide L_C(T).
* A25 -- L-poly verification [L_C(1)] D = 0 on random divisors (interface; the
  divisor arithmetic that exercises it lands with genus-2/3 construction).
* A26 -- Jacobian-existence necessary conditions: integer non-negative point
  counts #C(F_{p^k}) consistent across k (Weil/Honda-Tate), plus the
  Waterhouse existence test for each elliptic cofactor.

Point counts are computed *exactly* from the integer coefficients of L_C by
Newton's identities (power sums of the Frobenius eigenvalues) -- no numerical
root-finding, no generic point counting at large p (spec section 2).

All polynomials here are lists of Python ``int`` coefficients in ascending
degree; these are integers (coefficients of L in Z[T]), never field elements.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import List, Optional, Tuple


# ----------------------------------------------------------------- Weil polys
def weil_poly_elliptic(p: int, t: int) -> List[int]:
    """h_{E'}(T) = 1 - t T + p T^2 (the L-polynomial of an elliptic curve)."""
    return [1, -t, p]


def poly_mul(a: List[int], b: List[int]) -> List[int]:
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    return out


def poly_divmod(num: List[int], den: List[int]) -> Tuple[List[int], List[int]]:
    """Exact integer polynomial division (ascending coeffs). Returns (q, r)."""
    num = num[:]
    # strip trailing zeros of den
    d = den[:]
    while d and d[-1] == 0:
        d.pop()
    if not d:
        raise ZeroDivisionError("divide by zero polynomial")
    while num and num[-1] == 0:
        num.pop()
    q = [0] * (max(len(num) - len(d) + 1, 0))
    rem = num[:]
    for i in range(len(q) - 1, -1, -1):
        if len(rem) < len(d) + i:
            continue
        lead = rem[len(d) - 1 + i]
        if lead % d[-1] != 0:
            # non-integer quotient -> not divisible; return fractional-free remainder
            return q, rem
        c = lead // d[-1]
        q[i] = c
        for k in range(len(d)):
            rem[i + k] -= c * d[k]
        while rem and rem[-1] == 0:
            rem.pop()
    return q, rem


def divides(l_e: List[int], l_c: List[int]) -> bool:
    """A24: does L_E divide L_C over Z (exact, integer quotient)."""
    _, r = poly_divmod(l_c, l_e)
    return all(c == 0 for c in r)


# ---------------------------------------------------- power sums / point counts
def power_sums_from_weil(l_c: List[int], kmax: int) -> List[int]:
    """Power sums p_k = sum_i alpha_i^k of the Frobenius eigenvalues.

    ``l_c`` is the L-polynomial in ascending-coefficient form with ``l_c[0] = 1``
    and ``L_C(T) = prod_i (1 - alpha_i T)``.  Hence the elementary symmetric
    functions of the alpha_i are ``e_k = (-1)^k l_c[k]`` (with ``e_0 = 1``), and
    Newton's identities give the power sums.  Exact integer arithmetic; no
    root-finding.
    """
    if not l_c or l_c[0] != 1:
        raise ValueError("L-polynomial must be ascending with L(0) = 1")
    deg = len(l_c) - 1
    e = [((-1) ** k) * l_c[k] for k in range(deg + 1)]  # e[0] = 1
    psum: List[int] = []
    for k in range(1, kmax + 1):
        acc = 0
        for i in range(1, k):
            acc += ((-1) ** (i - 1)) * e[i] * psum[k - i - 1]
        ek = e[k] if k <= deg else 0
        acc += ((-1) ** (k - 1)) * k * ek
        psum.append(acc)
    return psum


def point_counts(l_c: List[int], p: int, g: int) -> List[int]:
    """#C(F_{p^k}) for k = 1..g, from L_C exactly (via power sums).

    #C(F_{p^k}) = p^k + 1 - sum_i alpha_i^k, where alpha_i are the roots of the
    Frobenius char polynomial (reciprocal roots of L_C).
    """
    ps = power_sums_from_weil(l_c, g)
    return [p ** k + 1 - ps[k - 1] for k in range(1, g + 1)]


# ------------------------------------------------- Waterhouse existence (A26)
def elliptic_trace_exists(p: int, t: int) -> bool:
    """Is t the trace of some elliptic curve over the prime field F_p?

    Deuring/Waterhouse for prime p: |t| <= 2 sqrt(p) and either gcd(t, p) = 1
    (ordinary) or t = 0 (supersingular).
    """
    if t * t > 4 * p:
        return False
    if t == 0:
        return True
    return math.gcd(t, p) == 1


# --------------------------------------------- existence filter (section 4.0)
@dataclass
class GenusTwoCandidate:
    """A candidate genus-2 isogeny class E x E' that may contain a Jacobian."""

    cofactor_trace: int
    l_poly: List[int]              # L_C = L_E * L_{E'}
    point_counts: List[int]        # [#C(F_p), #C(F_{p^2})]
    l_e_divides: bool
    point_counts_ok: bool
    cofactor_exists: bool
    is_product_obstruction: Optional[bool] = None  # HNR split-Jacobian note
    admissible: bool = field(default=False)


def existence_filter_genus2(p: int, t: int) -> List[GenusTwoCandidate]:
    """A4.0 existence filter for genus 2 with an E-factor (A23 + A24 + A26).

    Enumerate elliptic cofactors E' (by trace t'); form the dimension-2 Weil
    polynomial L_C = L_E * L_{E'}; keep those where L_E | L_C (always, by
    construction), the point counts #C(F_{p^k}) are non-negative integers for
    k = 1, 2, and the cofactor trace is realised over F_p.

    Returns every candidate with its verdicts recorded; ``admissible`` is the
    AND of the necessary conditions.  (A Jacobian need not exist even when
    admissible -- the Howe-Nart-Ritzenthaler decision is the next refinement;
    see ``is_product_obstruction``.)
    """
    l_e = weil_poly_elliptic(p, t)
    bound = math.isqrt(4 * p)
    out: List[GenusTwoCandidate] = []
    for tp in range(-bound, bound + 1):
        exists = elliptic_trace_exists(p, tp)
        l_cof = weil_poly_elliptic(p, tp)
        l_c = poly_mul(l_e, l_cof)
        ldiv = divides(l_e, l_c)
        counts = point_counts(l_c, p, 2)
        counts_ok = all(c >= 0 for c in counts)
        # Howe-Nart-Ritzenthaler: a product E x E' of elliptic curves is the
        # Jacobian of a (possibly reducible) genus-2 curve except in explicit
        # degenerate cases.  We flag the always-reducible product note here; the
        # full HNR case split is a documented refinement (see README coverage).
        product_obstruction = (tp == t)  # E x E (square) is the notable edge case
        admissible = bool(ldiv and counts_ok and exists)
        out.append(
            GenusTwoCandidate(
                cofactor_trace=tp,
                l_poly=l_c,
                point_counts=counts,
                l_e_divides=ldiv,
                point_counts_ok=counts_ok,
                cofactor_exists=exists,
                is_product_obstruction=product_obstruction,
                admissible=admissible,
            )
        )
    return out


# ------------------------------------------------- A25 verification interface
def verify_l_on_divisors(l_c_value_at_1: int, divisors, scalar_mul) -> bool:
    """A25: check [L_C(1)] D = 0 (identity) on supplied random divisors D.

    ``scalar_mul(n, D)`` must return n*D in the Jacobian and an identity test.
    This is the interface used in exhaustive and targeted mode to *verify* a
    constructed L_C rather than generically counting points; the genus-2/3
    divisor arithmetic that provides ``scalar_mul`` lands with the construction
    milestones (M2+).  Returns True iff every supplied divisor is annihilated.
    """
    n = l_c_value_at_1
    for D in divisors:
        if not scalar_mul(n, D):
            return False
    return True


def l_value_at_1(l_c: List[int]) -> int:
    return sum(l_c)
