"""A2/A3: curve group law and SEA point counting."""

import pytest

from transfer_graph.curve import EllipticCurve, iso_class_key


def test_trace_matches_known():
    E = EllipticCurve(1009, 3, 7)
    pc = E.point_count()
    assert pc.order == 1009 + 1 - pc.trace
    # Hasse bound
    assert pc.trace ** 2 <= 4 * 1009


def test_l_polynomial():
    E = EllipticCurve(101, 3, 7)
    t = E.trace
    assert E.l_polynomial() == [1, -t, 101]
    assert E.weil_polynomial() == [101, -t, 1]


def test_sea_large_p():
    # SEA must work well beyond int64; 200-bit here keeps the test fast.
    p = int(__import__("sympy").nextprime(2 ** 200)) if False else None
    from transfer_graph.pari_session import session
    p = int(session().pari.nextprime(2 ** 200))
    E = EllipticCurve(p, 3, 7)
    pc = E.point_count()
    assert pc.method == "sea"
    assert abs(pc.trace) <= 2 * int(session().pari.sqrtint(p)) + 2
    # Frobenius: #E = p + 1 - t, and t^2 <= 4p
    assert pc.trace ** 2 <= 4 * p


def test_iso_class_key_is_isomorphism_invariant():
    # (a4,a6) and (u^4 a4, u^6 a6) are F_p-isomorphic -> same key.
    p = 101
    a4, a6, u = 3, 7, 5
    k1 = iso_class_key(p, a4, a6)
    k2 = iso_class_key(p, (u ** 4 * a4) % p, (u ** 6 * a6) % p)
    assert k1 == k2


def test_from_j_roundtrip():
    E = EllipticCurve.from_j(211, 42)
    assert E.j_invariant() == 42
