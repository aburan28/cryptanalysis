"""schottky.py -- Igusa's Schottky form J on the 136 even constants, over F_{q^2}.

The 24 CKS coset characteristics are transcribed EXACTLY from impl_m3/schottky_c.py
(the rows() construction of m1,m2,m3,n1,n2,n3 -- verified digit-by-digit against
Chua-Kummer-Sturmfels Thm 2.1 there, and the whole evaluation validated over C on the
CKS Example 2.2 Jacobian, on decomposable block periods, and on generic non-Jacobians).

Characteristics are (alpha, beta) pairs of 4-bit ints, bit i = coordinate i (LSB).
Even constant of characteristic (al, be) = V16[al][be]  (level-(2,2) state; the lift
b4 with digits 0/1 = be itself, reduction sign +1 -- matches impl_m3/j_from_level4.py).

  pi_i = product over the 8 characteristics of azygetic coset i of the even constant
  J    = pi1^2 + pi2^2 + pi3^2 - 2 (pi1 pi2 + pi1 pi3 + pi2 pi3)
  J == 0 (in F_{q^2})  iff  the ppav is in the closure of the Jacobian locus
  (smooth genus-4 Jacobians AND decomposables; detect decomposables by the
  Mumford-Poor vanishing pattern, e.g. 55/136 for E^4).

EXACT combinatorial validations in tests.py: 24 distinct even characteristics, three
disjoint cosets of size 8, azygetic sign e(m1)e(m2)e(m3)e(m1+m2+m3) = -1.
J == 0 exactly on constant states (all coset factors equal) and when a whole coset
vanishes.  Semantic J behaviour (Jacobian vs non-Jacobian) awaits integration states.
"""

from theta_maps import N2, popc, dot_parity

# ---- the 24 characteristics (impl_m3/schottky_c.py / theory_t1/igusa_choices.py) ----


def rows(M):
    return tuple(sum(M[i][j] << i for i in range(4)) for j in (0, 1))


m = [rows([[1, 1], [0, 0], [1, 1], [0, 0]]),
     rows([[0, 1], [0, 0], [0, 0], [1, 0]]),
     rows([[0, 1], [0, 0], [1, 1], [1, 1]])]
n = [rows([[0, 1], [0, 1], [0, 1], [1, 0]]),
     rows([[0, 0], [0, 0], [1, 0], [1, 1]]),
     rows([[0, 1], [0, 0], [1, 1], [0, 1]])]


def char_add(c, d):
    return (c[0] ^ d[0], c[1] ^ d[1])


def char_parity(c):
    return dot_parity(c[0], c[1])


def e_sign(c):
    """e(m) = (-1)^{4 a.b} = (-1)^{popc(alpha & beta)}."""
    return -1 if dot_parity(c[0], c[1]) else 1


Ngrp = [((a * n[0][0]) ^ (b * n[1][0]) ^ (c * n[2][0]),
         (a * n[0][1]) ^ (b * n[1][1]) ^ (c * n[2][1]))
        for a in (0, 1) for b in (0, 1) for c in (0, 1)]
assert len(set(Ngrp)) == 8

COSETS = [sorted(char_add(mi, x) for x in Ngrp) for mi in m]
ALL24 = [c for cs in COSETS for c in cs]

# structural facts (asserted at import: pure combinatorics, must hold exactly)
assert all(char_parity(c) == 0 for c in ALL24)
assert len(set(ALL24)) == 24
assert all(len(cs) == 8 for cs in COSETS)
assert not (set(COSETS[0]) & set(COSETS[1]) or set(COSETS[1]) & set(COSETS[2])
            or set(COSETS[0]) & set(COSETS[2]))
_m123 = char_add(char_add(m[0], m[1]), m[2])
assert e_sign(m[0]) * e_sign(m[1]) * e_sign(m[2]) * e_sign(_m123) == -1   # azygetic


# ---------------------------------------------------------------- evaluation
def even_constant(V16, ch):
    """theta[ch] from the level-(2,2) state: V16[al][be], lift b4 = digits of be."""
    return V16[ch[0]][ch[1]]


def pi_values(V16):
    """pi_i = product of the 8 even constants of coset i (i = 0,1,2)."""
    pis = []
    for cs in COSETS:
        p = even_constant(V16, cs[0])
        for c in cs[1:]:
            p = p * even_constant(V16, c)
        pis.append(p)
    return pis


def J_of(V16):
    """Igusa's J from the state; returns (J, pi1, pi2, pi3).  J == 0 is the test."""
    p1, p2, p3 = pi_values(V16)
    J = (p1 * p1 + p2 * p2 + p3 * p3
         - 2 * (p1 * p2 + p1 * p3 + p2 * p3))
    return J, p1, p2, p3


def is_jacobian(V16):
    """J == 0 in F_{q^2} (exact test; over finite fields there is no tolerance)."""
    J, _, _, _ = J_of(V16)
    return J == 0


def mumford_poor_report(V16):
    """(n_even, n_vanishing_even, list_of_vanishing) over the 136 even constants."""
    from theta_maps import EVEN_CHARS, vanishing_report
    van = vanishing_report(V16)
    return len(EVEN_CHARS), len(van), van
