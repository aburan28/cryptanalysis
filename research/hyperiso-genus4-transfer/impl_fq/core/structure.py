"""structure.py -- Sp_8(Z) STRUCTURE CHANGES on characteristics and on the state, over F_{q^2}.

Purpose (impl_m4/RESULTS.md): to make an arbitrary maximal-isotropic kernel standard,
apply a structure change gamma in Sp_8(Z) (a BFS word of length <= 10 over 14 generators)
to the DOMAIN, run the standard-kernel step, and undo.  This module implements:
  * the characteristic remap + multiplier kappa of each generator, with EXACT integer
    exponents in Z/8 (kappa = zeta8^e, zeta8 the canonical generator of mu_8 in F_{q^2};
    mu_8 exists for every odd q since 8 | q^2-1 -- e.g. q=11: 8 | 120);
  * the state action  V^gamma[m] = kappa(gamma,m) * V[gamma.m]  on the 256 canonical
    level-(2,2) entries V16[al][be] (the analytic det(C tau+D)^{1/2} factor is absorbed
    projectively; only the relative mu_8 multipliers act -- 15 of them per word must be
    rational in the base field, flagged OPEN in impl_m4);
  * the Lagrangian (kernel) enumeration and the BFS reaching all 2295 kernels,
    transcribed EXACTLY from impl_m4/t2_bfs.py (generator list and order verbatim,
    including its quirk that D_swap12 carries the same matrix as D_swap01 -- kept to
    reproduce the validated word-length histogram).

Closed forms (impl_m4/RESULTS.md Sec. 1, t1_tables.py cf_S/cf_TB/cf_D; genus 4, C_S = 1):
  S  = [[0,I],[-I,0]]:  gamma.m = (b; -a)   [canonical (beta; alpha)],
       kappa = eps_red * exp(-2 pi i a.b)                      -> e = (-2 popc(a.b) + 4 s) mod 8
  T_B (B integral symmetric): gamma.m = canon(a; b + B a + diag(B)/2),
       kappa = eps_red * exp(-pi i a.B.a - 2 pi i a.diag(B)/2) -> e = (-a.B.a - 2 a.diag(B) + 4 s) mod 8
  D_L (L in GL_4(Z)):  theta[a;b](0|L tau L^t) = theta[L^t a; L^{-1} b](0|tau),
       kappa = eps_red                                        -> e = 4 s
(a, b half-integral LIFTS internally, 2-scaled integer vectors; eps_red = reduction sign
of the second characteristic; first-characteristic integer shifts are sign-free.)
Composition: contravariant, (g2 g1).m = g1.(g2.m); multipliers compose exactly in Z/8
(the mu_2 defect of impl_m4 concerns analytic sqrt branches, not these closed forms).

EXACT validations in tests.py: BFS coverage 2295/2295 + histogram + K1 word = [S];
generator remaps are bijections of the 256 characteristics preserving parity;
kappa(S, first-kind) = 1 (the validated T3 anchor); the Gamma(2,4)/Dartois Remark 18
reconciliation (diagonal zeta_8^{-<delta|B delta>} action on the first-kind block);
F_S o F_S = id, F_{T_B} o F_{T_-B} = id, F_{D_L} o F_{D_{L^-1}} = id; word-then-inverted-
word = id on states; sequential state application == composed closed-form rule.
"""

from collections import deque, Counter
import itertools

from theta_maps import N2, popc, dot_parity

G = 4

# ---------------------------------------------------------------- small int matrix helpers
def bits4(x):
    """4-bit int -> tuple of 4 ints (bit i = coordinate i)."""
    return tuple((x >> i) & 1 for i in range(G))


def matvec4(M, v):
    return tuple(sum(M[i][j] * v[j] for j in range(G)) for i in range(G))


def matmul4(A, Bm):
    return tuple(tuple(sum(A[i][k] * Bm[k][j] for k in range(G)) for j in range(G))
                 for i in range(G))


def det4(M):
    d = 0
    for perm in itertools.permutations(range(G)):
        sgn = 1
        seen = [False] * G
        # sign of permutation by cycle parity
        for i in range(G):
            if not seen[i]:
                j, clen = i, 0
                while not seen[j]:
                    seen[j] = True
                    j = perm[j]
                    clen += 1
                if clen % 2 == 0:
                    sgn = -sgn
        d += sgn * M[0][perm[0]] * M[1][perm[1]] * M[2][perm[2]] * M[3][perm[3]]
    return d


def inv4(L):
    """Exact integer inverse of a unimodular 4x4 matrix (adjugate / det = +-1)."""
    d = det4(L)
    if d not in (1, -1):
        raise ValueError("matrix not unimodular")
    # adjugate via cofactors
    idx = list(range(G))
    adj = [[0] * G for _ in range(G)]
    for i in range(G):
        for j in range(G):
            sub = [[L[r][c] for c in idx if c != j] for r in idx if r != i]
            # 3x3 determinant
            s = (sub[0][0] * (sub[1][1] * sub[2][2] - sub[1][2] * sub[2][1])
                 - sub[0][1] * (sub[1][0] * sub[2][2] - sub[1][2] * sub[2][0])
                 + sub[0][2] * (sub[1][0] * sub[2][1] - sub[1][1] * sub[2][0]))
            adj[j][i] = s if (i + j) % 2 == 0 else -s
    inv = tuple(tuple(adj[i][j] * d for j in range(G)) for i in range(G))  # adj/det, det=+-1
    assert matmul4(L, inv) == tuple(tuple(1 if i == j else 0 for j in range(G)) for i in range(G))
    return inv


I4 = tuple(tuple(1 if i == j else 0 for j in range(G)) for i in range(G))


# ---------------------------------------------------------------- canonicalization
def canon_of2(a2, b2):
    """theta[a_lift; b_lift] = sign * theta_canon(ea; eb).
    a2 = 2*a_lift, b2 = 2*b_lift (integer 4-vectors).  Returns (ea, eb, s) with
    sign = (-1)^s and s the parity of <ea/2 | beta_red>, beta_red = (b2 - eb)/2
    (the lift rule theta[a; b+k] = exp(2 pi i a.k) theta[a;b], common.py canon_of)."""
    ea = sum((a2[i] & 1) << i for i in range(G))
    eb = sum((b2[i] & 1) << i for i in range(G))
    bred_par = 0
    for i in range(G):
        bred_i = (b2[i] - (b2[i] & 1)) >> 1          # exact, also for negatives
        bred_par |= (bred_i & 1) << i
    s = popc(ea & bred_par) & 1
    return ea, eb, s


# ---------------------------------------------------------------- generator rules
def rule_S(al, be):
    """S: gamma.m = canon(b; -a);  kappa exponent = (-2 a.b + 4 s) mod 8  (C_S = 1 in g=4)."""
    a2, b2 = bits4(al), bits4(be)
    ta2 = b2
    tb2 = tuple(-x for x in a2)
    ea, eb, s = canon_of2(ta2, tb2)
    k = popc(al & be)
    return (ea, eb), (-2 * k + 4 * s) % 8


def make_rule_TB(B):
    """T_B: gamma.m = canon(a; b + B a + diag(B)/2);
    kappa exponent = (-a.B.a - 2 a.diag(B) + 4 s) mod 8.  B: 4x4 integral symmetric."""
    def rule(al, be):
        a2, b2 = bits4(al), bits4(be)
        Ba = matvec4(B, a2)
        bl2 = tuple(b2[i] + Ba[i] + B[i][i] for i in range(G))
        ea, eb, s = canon_of2(a2, bl2)
        qBq = sum(B[i][j] * a2[i] * a2[j] for i in range(G) for j in range(G))
        adB = sum(B[i][i] * a2[i] for i in range(G))
        return (ea, eb), (-qBq - 2 * adB + 4 * s) % 8
    return rule


def make_rule_D(L):
    """D_L: gamma.m = canon(L^t a; L^{-1} b);  kappa exponent = 4 s mod 8."""
    Li = inv4(L)
    Lt = tuple(tuple(L[j][i] for j in range(G)) for i in range(G))       # L^t
    def rule(al, be):
        a2, b2 = bits4(al), bits4(be)
        ta2 = matvec4(Lt, a2)
        tb2 = matvec4(Li, b2)
        ea, eb, s = canon_of2(ta2, tb2)
        return (ea, eb), (4 * s) % 8
    return rule


# ---------------------------------------------------------------- the 14 generators (t2_bfs.py verbatim)
def _zeros():
    return [[0] * G for _ in range(G)]


def _Tsym(i, j):
    B = _zeros()
    B[i][j] = B[j][i] = 1
    return tuple(tuple(r) for r in B)


def _Tdiag(i):
    B = _zeros()
    B[i][i] = 1
    return tuple(tuple(r) for r in B)


_L_shear = tuple(tuple((1 if (i == j) else 0) or (1 if (i == 0 and j == 1) else 0)
                       for j in range(G)) for i in range(G))               # I + E01
_SWAP01 = [1, 0, 2, 3]
_L_swap = tuple(tuple(1 if j == _SWAP01[i] else 0 for j in range(G)) for i in range(G))
                # = np.eye(4)[[1,0,2,3]]  (row i = e_{perm[i]})


def _M2_of_S():
    M = [[0] * 8 for _ in range(8)]
    for i in range(G):
        M[i][4 + i] = 1
        M[4 + i][i] = 1                      # -I = I mod 2
    return M


def _M2_of_T(B):
    M = [[0] * 8 for _ in range(8)]
    for i in range(G):
        M[i][i] = 1
        for j in range(G):
            M[i][4 + j] = B[i][j] & 1
        M[4 + i][4 + i] = 1
    return M


def _M2_of_D(L):
    Li = inv4(L)
    M = [[0] * 8 for _ in range(8)]
    for i in range(G):
        for j in range(G):
            M[i][j] = L[i][j] & 1
            M[4 + i][4 + j] = Li[j][i] & 1   # (L^{-1})^t = inv(L) transposed
    return M


class Gen:
    __slots__ = ("name", "op", "rule", "M2")

    def __init__(self, name, op, rule, M2):
        self.name = name
        self.op = op            # ('S', None) | ('T', B) | ('D', L)
        self.rule = rule        # (al, be) -> ((ta, tb), kappa_exp in Z/8)
        self.M2 = M2            # 8x8 mod-2 matrix for the Lagrangian action


def op_rule(op):
    kind, param = op
    if kind == "S":
        return rule_S
    if kind == "T":
        return make_rule_TB(param)
    if kind == "D":
        return make_rule_D(param)
    raise ValueError(kind)


def op_M2(op):
    kind, param = op
    if kind == "S":
        return _M2_of_S()
    if kind == "T":
        return _M2_of_T(param)
    if kind == "D":
        return _M2_of_D(param)
    raise ValueError(kind)


def make_gen(name, op):
    return Gen(name, op, op_rule(op), op_M2(op))


# GEN list: order and matrices VERBATIM from impl_m4/t2_bfs.py (D_swap12 duplicates
# D_swap01's matrix there; kept identical to reproduce the validated BFS histogram).
GEN = [make_gen("S", ("S", None))]
for _i in range(G):
    GEN.append(make_gen("T_{E%d%d}" % (_i + 1, _i + 1), ("T", _Tdiag(_i))))
for _i, _j in [(i, j) for i in range(G) for j in range(i + 1, G)]:
    GEN.append(make_gen("T_{E%d%d+E%d%d}" % (_i + 1, _j + 1, _j + 1, _i + 1),
                        ("T", _Tsym(_i, _j))))
GEN.append(make_gen("D_shear01", ("D", _L_shear)))
GEN.append(make_gen("D_swap01", ("D", _L_swap)))
GEN.append(make_gen("D_swap12", ("D", _L_swap)))     # verbatim transcription (duplicate)
assert len(GEN) == 14

GEN_INDEX = {g.name: i for i, g in enumerate(GEN)}


def invert_op(op):
    """Inverse structure change as an op: S^-1 = S (S^2 = -I acts trivially, det = 1 in g=4),
    T_B^-1 = T_{-B}, D_L^-1 = D_{L^{-1}}."""
    kind, param = op
    if kind == "S":
        return ("S", None)
    if kind == "T":
        return ("T", tuple(tuple(-x for x in row) for row in param))
    if kind == "D":
        return ("D", inv4(param))
    raise ValueError(kind)


def invert_word(word):
    """The op-sequence undoing `word`: [inv(g) for g in reversed(word)]."""
    return [invert_op(GEN[g].op) for g in reversed(word)]


# ---------------------------------------------------------------- Lagrangians (kernels)
def span_from_basis(rows):
    s = {0}
    for v in rows:
        s |= {x ^ v for x in list(s)}
    return frozenset(s)


def _omega(p, q):
    """Weil pairing on F_2^8 (bit i<4 = m-part, bit i+4 = n-part):
    omega((m;n),(m';n')) = m.n' + n.m' mod 2."""
    return (popc((p & 0xF) & (q >> 4)) + popc((p >> 4) & (q & 0xF))) & 1


def all_lagrangians():
    """RREF enumeration of the 2295 maximal isotropic subspaces of F_2^8
    (Weil pairing m.n' + n.m'); transcribed from t2_bfs.py (same pivot/assignment
    enumeration and row-span construction; the isotropy test G J2 G^t = 0 is
    computed via the bit-pairing, an identical condition)."""
    lags = set()
    for piv in itertools.combinations(range(8), 4):
        freecols = [c for c in range(8) if c not in piv]
        nbits = [sum(1 for p in piv if p < c) for c in freecols]
        for assg in itertools.product(*[range(1 << nb) for nb in nbits]):
            Mx = [[0] * 8 for _ in range(4)]
            for r, p in enumerate(piv):
                Mx[r][p] = 1
            for c, nb, a in zip(freecols, nbits, assg):
                for j in range(nb):
                    if (a >> j) & 1:
                        Mx[j][c] = 1
            rints = [sum(Mx[r][c] << c for c in range(8)) for r in range(4)]
            if all(_omega(rints[r1], rints[r2]) == 0
                   for r1 in range(4) for r2 in range(4)):
                lags.add(span_from_basis(rints))
    return lags


def act_lag(M2, lag):
    """Mod-2 action of a structure change on a Lagrangian (set of 16 8-bit ints)."""
    masks = [sum(M2[r][c] << c for c in range(8)) for r in range(8)]
    out = []
    for p in lag:
        w = 0
        for r in range(8):
            w |= (popc(masks[r] & p) & 1) << r
        out.append(w)
    return frozenset(out)


L0 = frozenset(range(16))          # {(m;0)} = standard kernel K0
L1 = frozenset(16 * n for n in range(16))   # {(0;n)} = K1


class StructureBFS:
    """BFS from the standard kernel over the 14 generators (t2_bfs.py, verbatim order).
    Lazy singleton: reaches all 2295 Lagrangians, max word length 10."""

    _inst = None

    def __init__(self):
        self.parent = {L0: None}
        self.word = {L0: ()}
        dq = deque([L0])
        while dq:
            L = dq.popleft()
            for gi, g in enumerate(GEN):
                L2 = act_lag(g.M2, L)
                if L2 not in self.parent:
                    self.parent[L2] = (L, gi)
                    self.word[L2] = self.word[L] + (gi,)
                    dq.append(L2)
        self.histogram = dict(sorted(Counter(len(w) for w in self.word.values()).items()))
        self.maxlen = max(len(w) for w in self.word.values())

    @classmethod
    def get(cls):
        if cls._inst is None:
            cls._inst = cls()
        return cls._inst

    def kernel_word(self, L):
        """Generator-index word making the kernel L standard."""
        if L not in self.word:
            raise KeyError("Lagrangian not reached by the generator set")
        return self.word[L]

    def coverage(self):
        return len(self.word)


# ---------------------------------------------------------------- state action
def apply_op_state(V16, op, F):
    """V^g[m] = kappa(g,m) * V[g.m]  on the 256 canonical entries:
    out[al][be] = zeta8^e * V16[target], target = g.(al;be)  (bijection)."""
    rule = op_rule(op)
    out = [[None] * N2 for _ in range(N2)]
    for al in range(N2):
        for be in range(N2):
            (ta, tb), e = rule(al, be)
            out[al][be] = F.zeta8_pow(e) * V16[ta][tb]
    return out


def apply_state_word(V16, word_ops, F):
    """Apply a sequence of ops (word order: first element acts first on the period);
    equals the state action of gamma = product of the word (contravariant on chars)."""
    V = V16
    for op in word_ops:
        V = apply_op_state(V, op, F)
    return V


def compose_rule_word(word_ops):
    """Composed closed-form rule of gamma = product of the word: (al,be) ->
    ((target al, be), kappa exponent in Z/8).  Chain applies the LAST op first
    (contravariance), exactly as impl_m4/t1_tables.py compose_word."""
    def composed(al, be):
        m, e = (al, be), 0
        for op in reversed(word_ops):
            (ta, tb), k = op_rule(op)(m[0], m[1])
            m, e = (ta, tb), (e + k) % 8
        return m, e
    return composed


def apply_composed_state(V16, word_ops, F):
    """State action through the composed rule (must equal apply_state_word -- tested)."""
    rule = compose_rule_word(word_ops)
    out = [[None] * N2 for _ in range(N2)]
    for al in range(N2):
        for be in range(N2):
            (ta, tb), e = rule(al, be)
            out[al][be] = F.zeta8_pow(e) * V16[ta][tb]
    return out


# ---------------------------------------------------------------- misc exact checks
def gen_remap_is_bijection(g):
    """The characteristic remap of a generator is a bijection of the 256 canonical
    characteristics, preserving parity (validated over C in impl_m4)."""
    seen = set()
    for al in range(N2):
        for be in range(N2):
            (ta, tb), _ = g.rule(al, be)
            if dot_parity(ta, tb) != dot_parity(al, be):
                return False
            if (ta, tb) in seen:
                return False
            seen.add((ta, tb))
    return len(seen) == 256
