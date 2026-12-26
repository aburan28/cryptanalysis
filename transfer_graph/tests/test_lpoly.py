"""A23/A24/A25/A26: L-polynomials, divisibility, point counts, existence filter."""

import pytest

from transfer_graph import lpoly


def test_divides():
    l_e = [1, -5, 101]
    l_cof = [1, 3, 101]
    l_c = lpoly.poly_mul(l_e, l_cof)
    assert lpoly.divides(l_e, l_c)
    assert not lpoly.divides([1, -4, 101], l_c)  # wrong trace


def test_point_counts_match_pari_curve():
    """A26: exact power-sum point counts agree with PARI's hyperellcharpoly.

    Genus-2 curve y^2 = x^5 + 3x + 1 over F_101 (charpoly from PARI):
    x^4 - 15 x^3 + 148 x^2 - 1515 x + 10201, i.e. L_C = [1,-15,148,-1515,10201].
    """
    l_c = [1, -15, 148, -1515, 10201]
    assert lpoly.point_counts(l_c, 101, 2) == [87, 10273]


def test_point_counts_elliptic():
    assert lpoly.point_counts([1, -58, 1009], 1009, 1) == [1009 + 1 - 58]


def test_waterhouse():
    # t=0 (supersingular) always exists over a prime field
    assert lpoly.elliptic_trace_exists(101, 0)
    # ordinary with gcd(t,p)=1 and |t|<=2sqrt(p)
    assert lpoly.elliptic_trace_exists(101, 11)
    # out of Hasse range
    assert not lpoly.elliptic_trace_exists(101, 30)


def test_existence_filter():
    """A23/A24: every emitted candidate has L_E | L_C and non-negative counts."""
    E_trace = 11
    p = 101
    cands = lpoly.existence_filter_genus2(p, E_trace)
    l_e = [1, -E_trace, p]
    for c in cands:
        assert lpoly.divides(l_e, c.l_poly) == c.l_e_divides
        if c.admissible:
            assert c.l_e_divides
            assert all(x >= 0 for x in c.point_counts)
            assert c.cofactor_exists
    # the cofactor-trace range is the full Hasse interval
    import math
    bound = math.isqrt(4 * p)
    assert {c.cofactor_trace for c in cands} == set(range(-bound, bound + 1))


def test_l_value():
    assert lpoly.l_value_at_1([1, -15, 148, -1515, 10201]) == 1 - 15 + 148 - 1515 + 10201
