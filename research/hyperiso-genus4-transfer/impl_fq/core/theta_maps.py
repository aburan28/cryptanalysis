"""theta_maps.py -- level-(2,2) <-> level-4 linear maps and index bookkeeping.

CONVENTIONS (IMPLEMENTATION_MANIFEST Sec. 7 / impl_m5/RESULTS.md Sec. 0 -- follow EXACTLY):
  * index encoding: bit i / base-4 digit i = coordinate i  (LSB = coordinate 0).
    WARNING: itertools.product tuples are MSB-first -- NEVER use them as indices
    without conversion (the impl_m5 bug).
  * Theta[a;b]: a = alpha/2 half-integral FIRST characteristic (alpha a 4-bit int);
    b LIFTED second characteristic: at level 4 the lift is b4 in (Z/4)^4 encoded as a
    base-4 code k4 in 0..255 (digit i = coordinate i), b = b4/2 NOT reduced mod 1.
  * lift rule:  Theta[al/2; (bpr+2k)/2] = (-1)^{al . k} Theta[al/2; bpr/2]  (bpr in (Z/2)^4).
  * V  = level-(2,2) constants.  Fundamental (canonical) storage: V16[al][bpr],
    16x16, al = first char bits, bpr = second char mod 2.  The lifted 16x256 array
    Vfull[al][k4] is V16 spread over (Z/4)^4 by the lift rule.
  * Q  = level-4 null point: Q[k4] = Theta[0; k4/4](0|tau/4), k4 a base-4 code.

Scalar type: anything with +,*,unary -,/ (Fq2 from field.py, complex for cross-checks
against the C validations).  inv16 = 1/16 in the scalar type.

Maps (impl_m3/quartering2.py, impl_m5/theta_core.py -- both validated over C):
  (D2)  Q[k4]   = sum_al Vfull[al][k4]                       (quartering forward)
  (D1)  Vfull[al][k4] = (1/16) sum_be (-1)^{al.be} Q[add4(k4, 2*be)]   (inverse; add4 =
        digit-wise addition mod 4; 2*be = base-4 code with digits 2*bit_i(be)).
Exact linear-algebra identities (validated in tests.py, no field theory needed):
  D1(D2(V16)) = V16 on ALL 16x16 arrays;  D1(Q) is always lift-consistent.
"""

G = 4
N2 = 16          # |(Z/2)^4|
N4 = 256         # |(Z/4)^4|


# ---------------------------------------------------------------- indices
def popc(x):
    return bin(x).count("1")


def dot_parity(a, b):
    """F_2 dot product of two 4-bit ints, mod 2."""
    return popc(a & b) & 1


def k4_of(bpr, kdiv):
    """base-4 code from second-char bits bpr (digit mod 2) and lift bits kdiv (digit div 2)."""
    c = 0
    for i in range(G):
        c |= ((bpr >> i) & 1) << (2 * i)
        c |= (((kdiv >> i) & 1) << (2 * i + 1))
    return c


def bpr_of(k4):
    """k4 mod 2, as a 4-bit int (digit i mod 2 = coordinate i bit i)."""
    b = 0
    for i in range(G):
        b |= ((k4 >> (2 * i)) & 1) << i
    return b


def kdiv_of(k4):
    """k4 div 2 digit-wise, as a 4-bit int (the lift k in the lift rule)."""
    b = 0
    for i in range(G):
        b |= ((k4 >> (2 * i + 1)) & 1) << i
    return b


def add4(k4, k4b):
    """digit-wise addition mod 4 of two base-4 codes."""
    c = 0
    for i in range(G):
        d = (((k4 >> (2 * i)) & 3) + ((k4b >> (2 * i)) & 3)) % 4
        c |= d << (2 * i)
    return c


def code2(be):
    """base-4 code of the lift vector 2*be (digits 2*bit_i(be))."""
    c = 0
    for i in range(G):
        c |= (2 * ((be >> i) & 1)) << (2 * i)
    return c


# the 16 codes of the subgroup 2*(Z/2)^4 <= (Z/4)^4 (t in {0,2}^4)
T2_CODES = [code2(u) for u in range(N2)]


def sgn(v, s):
    """v * (sign s in {+1,-1}) for any scalar type with unary minus."""
    return v if s == 1 else -v


# ---------------------------------------------------------------- Hadamard
# H[chi][eps] = (-1)^{chi . eps}  on 16-vectors;  H.H = 16 I.
H16 = [[(-1) ** popc(c & e) for e in range(N2)] for c in range(N2)]


def hadamard(v):
    """H @ v for a 16-vector (scalar entries)."""
    return [sum(H16[c][e] * v[e] for e in range(N2)) for c in range(N2)]


def hadamard_mat(M):
    """H @ M for a 16x16 list-of-lists."""
    return [[sum(H16[c][e] * M[e][j] for e in range(N2)) for j in range(N2)] for c in range(N2)]


# ---------------------------------------------------------------- parity / vanishing
def parity(al, bpr):
    """Characteristic parity: 0 = even (potentially nonzero), 1 = odd (vanishes)."""
    return dot_parity(al, bpr)


EVEN_CHARS = [(al, bpr) for al in range(N2) for bpr in range(N2) if parity(al, bpr) == 0]   # 136
ODD_CHARS = [(al, bpr) for al in range(N2) for bpr in range(N2) if parity(al, bpr) == 1]    # 120


def apply_odd_vanishing(V16, zero=None):
    """Zero the 120 odd-characteristic entries (all odd constants vanish on a ppav).
    `zero` = additive zero of the scalar type (inferred from a zero entry if omitted)."""
    if zero is None:
        zero = zero_scalar_of(V16)
    return [[V16[al][bpr] if parity(al, bpr) == 0 else zero for bpr in range(N2)]
            for al in range(N2)]


def zero_scalar_of(V16):
    """The additive zero of the scalar type, read off an all-zero row if present."""
    for al in range(N2):
        for bpr in range(N2):
            if V16[al][bpr] == 0:
                return V16[al][bpr]
    raise ValueError("no zero entry to infer scalar zero; pass explicit zero")


def vanishing_report(V16):
    """Mumford-Poor style report: which of the 136 even constants are (exactly) zero."""
    return [(al, bpr) for (al, bpr) in EVEN_CHARS if V16[al][bpr] == 0]


# ---------------------------------------------------------------- V16 <-> Vfull
def lift_V(V16):
    """Vfull[al][k4] = (-1)^{al . kdiv(k4)} * V16[al][bpr(k4)]   (the lift rule)."""
    out = []
    for al in range(N2):
        row = [sgn(V16[al][bpr_of(k4)], -1 if dot_parity(al, kdiv_of(k4)) else 1)
               for k4 in range(N4)]
        out.append(row)
    return out


def project_V(Vfull):
    """Fundamental 16x16 array: entries at lifts b4 with digits in {0,1} (kdiv = 0)."""
    return [[Vfull[al][k4_of(bpr, 0)] for bpr in range(N2)] for al in range(N2)]


def is_lift_consistent(Vfull):
    """Check Vfull[al][add4(k4, 2*d)] == (-1)^{al.d} Vfull[al][k4] for all al, k4, d."""
    for al in range(N2):
        for k4 in range(N4):
            v = Vfull[al][k4]
            for d in range(N2):
                w = Vfull[al][add4(k4, code2(d))]
                if sgn(v, -1 if dot_parity(al, d) else 1) != w:
                    return False
    return True


# ---------------------------------------------------------------- (D2) and (D1)
def Q_from_V16(V16):
    """(D2) with lifts: Q[k4] = sum_al (-1)^{al . kdiv} V16[al][bpr(k4)]."""
    Q = []
    for k4 in range(N4):
        bpr, kdiv = bpr_of(k4), kdiv_of(k4)
        Q.append(sum(sgn(V16[al][bpr], -1 if dot_parity(al, kdiv) else 1)
                     for al in range(N2)))
    return Q


def Q_from_Vfull(Vfull):
    """(D2) plain: Q[k4] = sum_al Vfull[al][k4]."""
    return [sum(Vfull[al][k4] for al in range(N2)) for k4 in range(N4)]


def Vfull_from_Q(Q, inv16):
    """(D1): Vfull[al][k4] = (1/16) sum_be (-1)^{al.be} Q[add4(k4, 2*be)].
    Output is ALWAYS lift-consistent (exact algebraic property, tested)."""
    out = []
    for al in range(N2):
        row = []
        for k4 in range(N4):
            s = 0
            for be in range(N2):
                s = s + sgn(Q[add4(k4, code2(be))], -1 if dot_parity(al, be) else 1)
            row.append(s * inv16)
        out.append(row)
    return out


def V16_from_Q(Q, inv16):
    """(D1) projected to the fundamental 16x16 grid."""
    return project_V(Vfull_from_Q(Q, inv16))
