"""thomae.py -- the START of the walk: deterministic Thomae/Guardia data from branch points.

Given 9 DISTINCT finite branch points a_1..a_9 in F_q (the 10th Weierstrass point is
infinity) of a hyperelliptic genus-4 curve y^2 = prod(x - a_i) * (deg-9 model), the
generalized Thomae formula (Guardia Thm 4.2, validated in impl_m3/guardia_check*.py,
RESEARCH_NOTE 21(g)) gives, for each 5+5 partition S of the 10 branch points
(4 finite + infinity vs the other 5 finite):

    theta[w_S]^4  =  c * s_S * W(S),     W(S) = V(S_fin) * V(S^c_fin),
    V(X) = signed Vandermonde  prod_{i<j in X, label order} (a_i - a_j),

with c ONE common unknown constant (per instance) and s_S in {+-1} the per-partition
signs (curve/level-structure dependent -- the START sign solver's job, NOT computed
here).  126 partitions give nonzero constants; exactly 10 even constants vanish.

The partition <-> characteristic dictionary is transcribed EXACTLY from
theory_t1/dictionary_g4.py (own construction, numerically verified there):
  * branch labels 1..9 and INF;  q_i = {2i-1, 2i},  p_i = {1..2i-1, 9}  (i = 1..4);
    basis = q_1..q_4, p_1..p_4 (8 subsets);  elt(m) = XOR of basis[k] over bits k of m
    (m an 8-bit int; bits 0..3 = q-part = alpha, bits 4..7 = p-part = beta).
  * coord: the 256 even-cardinality subsets of {1..9} <-> m in (Z/2)^8 (one rep per
    complement class; the rep avoiding infinity).
  * U_eta = {i in 1..9 : e*(eta({i,inf})) = -1} U {inf}  (e*(x;y) = (-1)^{alpha.beta});
    computed = {1,3,5,7,inf}.
  * the partition of characteristic m is  (T, T^c)  with  T = elt(m) XOR U  (T is the
    side CONTAINING infinity);  the constant is NONZERO iff m even AND |T| = 5; the 10
    vanishing even characteristics are those with |T| != 5 (vanishing third-kind).
  * first-kind (beta = 0): T_fin(eps) = {2k-1 if eps_k = 0 else 2k}  (the level-2
    Thomae subsets of impl_m3/thomae_match.py) -- asserted in tests.

EXACT validations in tests.py: the full dictionary_g4.py combinatorics (property (5)
for all 511 even subsets, census 126/10/120, U = {1,3,5,7,inf}, the published list of
10 vanishing characteristics), and the algebraic identity  W(eps) * D(eps) =
(-1)^{inv(eps)} * Delta_total  for the 16 first-kind eps (D = cross product, Delta =
total Vandermonde), which ties the Guardia form to the level-2 Thomae form.
"""

from functools import reduce as _reduce
from itertools import combinations as _combinations

G = 4
NPTS = 9                      # finite branch points, labels 1..9; 10th = INF
INF = "inf"
B_ALL = frozenset(range(1, NPTS + 1)) | {INF}


def _sd(sets):
    """Symmetric difference of an iterable of sets (XOR)."""
    return _reduce(lambda a, b: a ^ b, sets, frozenset())


# ---------------------------------------------------------------- the dictionary (transcribed)
Q_BASIS = [frozenset([2 * i - 1, 2 * i]) for i in range(1, G + 1)]               # q_i
P_BASIS = [frozenset(list(range(1, 2 * i)) + [NPTS]) for i in range(1, G + 1)]    # p_i = {1..2i-1, 9}
BASIS8 = Q_BASIS + P_BASIS


def elt(m):
    """The even subset of {1..9} characteristic of the 8-bit int m (bit k = basis[k])."""
    return _sd([BASIS8[k] for k in range(2 * G) if (m >> k) & 1])


COORD = {elt(m): m for m in range(1 << (2 * G))}    # even subset of {1..9} -> m


def xy(m):
    """m -> (alpha, beta) 4-bit ints: alpha = q-part (bits 0..3), beta = p-part (bits 4..7)."""
    return (m & 0xF, (m >> 4) & 0xF)


def un_xy(alpha, beta):
    return (alpha & 0xF) | ((beta & 0xF) << 4)


def _eta_class_of(i):
    """Class (x;y) of the 2-torsion point eta({i,inf}): the class of {1..9}\\{i}."""
    return xy(COORD[frozenset(j for j in range(1, NPTS + 1) if j != i)])


def U_eta():
    """U = {i in 1..9 : e*(eta({i,inf})) = -1} U {inf}  (dictionary_g4.py construction)."""
    U = set()
    for i in range(1, NPTS + 1):
        x, y = _eta_class_of(i)
        if bin(x & y).count("1") % 2 == 1:
            U.add(i)
    U.add(INF)
    return frozenset(U)


U = U_eta()                    # = {1, 3, 5, 7, inf}  (asserted at import)
assert U == frozenset([1, 3, 5, 7, INF]), "dictionary transcription broken: U = %s" % sorted(U, key=str)


# ---------------------------------------------------------------- partition data
def partition_of_m(m):
    """(T, vanishing): T = elt(m) XOR U (the 5-ish side containing infinity);
    vanishing = True iff |T| != 5 (only even m can be nonzero)."""
    T = _sd([elt(m), U])
    return T, (len(T) != 5)


PARTITIONS = [partition_of_m(m) for m in range(256)]

# census + the 10 vanishing even characteristics (pure combinatorics; asserted at import)
_CENSUS = {}
for m in range(256):
    alpha, beta = xy(m)
    par = bin(alpha & beta).count("1") % 2
    T, van = PARTITIONS[m]
    key = (par, not van)
    _CENSUS[key] = _CENSUS.get(key, 0) + 1
assert _CENSUS == {(0, True): 126, (0, False): 10, (1, False): 120}, _CENSUS

VANISHING_EVEN = [xy(m) for m in range(256)
                  if bin(xy(m)[0] & xy(m)[1]).count("1") % 2 == 0 and PARTITIONS[m][1]]
NONVANISHING_EVEN = [xy(m) for m in range(256)
                     if bin(xy(m)[0] & xy(m)[1]).count("1") % 2 == 0 and not PARTITIONS[m][1]]
assert len(VANISHING_EVEN) == 10 and len(NONVANISHING_EVEN) == 126


def first_kind_T(eps):
    """The 4 finite labels on the infinity side for the first-kind eps (beta = 0):
    T_fin = {2k-1 if eps_k = 0 else 2k}."""
    return frozenset((2 * (k + 1) if (eps >> k) & 1 else 2 * k + 1) for k in range(G))


for _eps in range(16):
    _m = un_xy(_eps, 0)
    _T, _van = PARTITIONS[_m]
    assert not _van and (_T - {INF}) == first_kind_T(_eps), "first-kind dictionary mismatch"


# ---------------------------------------------------------------- W values
def vandermonde(branch, labels):
    """Signed Vandermonde V(X) = prod_{i<j in X, label order} (a_i - a_j)."""
    labs = sorted(labels)
    v = None
    for ii in range(len(labs)):
        for jj in range(ii + 1, len(labs)):
            f = branch[labs[ii] - 1] - branch[labs[jj] - 1]
            v = f if v is None else v * f
    return v


def W_of_partition(branch, T):
    """W = V(T_fin) * V(T^c_fin);  T the infinity side (contains INF, 4 finite)."""
    Tf = T - {INF}
    Tc = B_ALL - T - {INF}
    return vandermonde(branch, Tf) * vandermonde(branch, Tc)


def thomae_table(branch):
    """START data from 9 distinct branch points (list of 9 field elements, label order).

    Returns a dict with:
      'by_char':   (alpha, beta) -> {'T': frozenset (5-label infinity side),
                                     'W': field element or None (vanishing),
                                     'vanishing': bool}
                   for all 256 characteristics (odd ones vanish identically too).
      'by_partition': frozenset T (the 126 nonvanishing partitions) -> (alpha, beta).
      'n_nonzero': 126, 'n_vanishing_even': 10.
    theta[w_S]^4 = c * s_S * W(S): c common unknown, s_S the per-instance signs."""
    if len(set(branch)) != NPTS:
        raise ValueError("branch points must be 9 distinct field elements")
    by_char = {}
    by_part = {}
    for m in range(256):
        alpha, beta = xy(m)
        T, van6 = PARTITIONS[m]
        odd = bin(alpha & beta).count("1") % 2 == 1
        if odd:
            Wv, van = None, True
        elif van6:
            Wv, van = None, True
        else:
            Wv, van = W_of_partition(branch, T), False
            by_part[T] = (alpha, beta)
        by_char[(alpha, beta)] = {"T": T, "W": Wv, "vanishing": van}
    return {"by_char": by_char, "by_partition": by_part,
            "n_nonzero": len(by_part), "n_vanishing_even": len(VANISHING_EVEN)}


# ---------------------------------------------------------------- exact cross-checks (level-2 form)
def D_cross(branch, T4):
    """D_eps = prod_{i in T4, j in 1..9 \\ T4} (a_i - a_j)  (impl_m3 level-2 Thomae form)."""
    rest = set(range(1, NPTS + 1)) - set(T4)
    v = None
    for i in sorted(T4):
        for j in sorted(rest):
            f = branch[i - 1] - branch[j - 1]
            v = f if v is None else v * f
    return v


def delta_total(branch):
    return vandermonde(branch, range(1, NPTS + 1))


def inversion_sign(T4):
    """(-1)^{#{(i,j): i in T4, j not in T4, i > j}} -- the exact sign in
    V(T4) V(T4^c) D(T4) = (-1)^{inv} Delta_total."""
    rest = set(range(1, NPTS + 1)) - set(T4)
    inv = sum(1 for i in T4 for j in rest if i > j)
    return -1 if inv % 2 else 1


def property5_check():
    """Transcribed combinatorial check of dictionary_g4.py: for every even subset S
    (rep without inf), e*(eta(S)) = (-1)^{(g+1-#(S XOR U))/2}.  Returns #verified."""
    cnt = 0
    for k in range(0, 2 * NPTS + 2, 2):
        for c in _combinations(range(1, NPTS + 1), k):
            S = frozenset(c)                        # even-cardinality, no inf
            x, y = xy(COORD[S])
            es = bin(x & y).count("1") % 2
            SoU = _sd([S, U])
            assert (len(SoU) - G - 1) % 2 == 0
            pred = ((G + 1 - len(SoU)) // 2) % 2
            assert es == pred, (sorted(S), es, pred)
            cnt += 1
    return cnt
