# e1_lib.py -- point counting for genus-4 curves over F_{q^i} (q odd) with numpy discrete-log tables.
#
# Field F_Q, Q = q^i, is built in PARI (ffgen / ffprimroot, PARI's defining polynomial).  An element is
# encoded as the integer  sum_j c_j q^j  where (c_0..c_{i-1}) is its coefficient vector; hence the element 0
# is 0, the elements of F_q are 0..q-1, and the elements of F_Q are exactly the integers 0..Q-1.
#
# Multiplication is a table lookup:  a*b = EXTE[LOG[a] + LOG[b]]  (LOG[0] = sentinel that lands in a zero zone).
# Addition is digit arithmetic (decode / add mod q / encode).
#
# Curves:
#  (H) hyperelliptic   y^2 = f(x), f monic squarefree of degree 9 (one point at infinity).
#  (T) trigonal / "cone" normal form:  xy + t^2 = 0  and  C(x,y,z,t) = 0 (cubic, vertex (0:0:1:0) not on C).
#      Points are counted through the rulings of the cone:  (x:y:z:t) = (s^2 mu : -r^2 mu : z : rs mu),
#      (r:s) in P^1, (mu:z) in P^1;  C gives a binary cubic G_{r:s}(mu,z) and
#      #C(F_Q) = sum_{(r:s)} #{(mu:z) in P^1(F_Q) : G_{r:s}(mu,z) = 0}.
#      For a ruling with mu^3-coefficient A3 != 0 we need the number m of distinct F_Q-roots of the monic cubic
#      g = x^3 + a x^2 + b x + c.  Let M be the matrix of the Q-Frobenius sigma on A = F_Q[x]/(g) in the basis
#      (1,x,x^2): M = I  <=>  g splits (m = 3);  Tr(M) = 1 + [x](R) + [x^2](R^2 mod g) with R = x^Q mod g equals
#      m for squarefree g (we use it for m in {0,1}).  When disc(g) = 0 all roots of g are F_Q-rational with a
#      repeated one, so m = 2 (or 1 for a triple root).
#      R = x^{q^i} mod g is obtained by i Frobenius steps  h -> h0^q + h1^q X + h2^q X^2,  X = x^q mod g.
import numpy as np, math, time
from sage.libs.pari import pari

def _c(v):
    return isinstance(v, (int, np.integer))

class TabField:
    def __init__(self, q, i, pari_mem=3 << 30):
        self.q, self.i = q, i
        self.Q = Q = q ** i
        pari.allocatemem(pari_mem)
        v = pari("my(Q=%d, g=ffprimroot(ffgen(Q,'a)), v=vector(Q-1), x=g^0); "
                 "for(k=1,Q-1, my(vv=Vecrev(lift(x.pol))); v[k]=sum(j=1,#vv,vv[j]*%d^(j-1)); x=x*g); Vecsmall(v)" % (Q, q))
        EXP = np.array(v.python_list_small(), dtype=np.int64)
        assert len(EXP) == Q - 1 and np.all(np.sort(EXP) == np.arange(1, Q, dtype=np.int64)), "exp table not a permutation"
        self.EXP = EXP
        s = 2 * (Q - 1)                      # sentinel log of 0: indices >= s are a zero zone
        LOG = np.full(Q, s, dtype=np.int64); LOG[EXP] = np.arange(Q - 1, dtype=np.int64); self.LOG = LOG
        # EXTE[k] = g^k for k < 2(Q-1) (covers every sum of two logs, max 2Q-4), and 0 for k >= 2(Q-1).
        # Largest index used: LOG[0]+LOG[0] = 4(Q-1), hence length 4(Q-1)+1.
        EXTE = np.zeros(4 * (Q - 1) + 1, dtype=np.int64)
        EXTE[:2 * (Q - 1)] = np.concatenate([EXP, EXP]); self.EXTE = EXTE
        INVT = np.zeros(s + 1, dtype=np.int64); INVT[0] = 1; INVT[1:Q - 1] = EXP[Q - 2:0:-1]; self.INVT = INVT
        FR = np.zeros(s + 1, dtype=np.int64); FR[:Q - 1] = EXP[(q * np.arange(Q - 1, dtype=np.int64)) % (Q - 1)]; self.FR = FR
        self.POW = q ** np.arange(i, dtype=np.int64)
        self._selftest()

    def _selftest(self):
        """Check table arithmetic against Sage's GF(Q) (built with PARI's defining polynomial) on random elements
        including 0 and 1."""
        from sage.all import GF, PolynomialRing
        q, Q = self.q, self.Q
        if self.i > 1:
            h = pari("ffinit(%d, %d, 'a)" % (q, self.i))
            hs = PolynomialRing(GF(q), 'a')([int(c) for c in h.Vecrev()])
            K = GF(Q, 'a', modulus=hs)
        else:
            K = None
        rng = np.random.default_rng(12345 + Q)
        t = np.concatenate([[0, 1, Q - 1, 2 % Q], rng.integers(0, Q, size=60)]).astype(np.int64)
        u = np.concatenate([[0, 1, Q - 1], rng.integers(0, Q, size=61)]).astype(np.int64)
        def dec(e):
            d = []; e = int(e)
            for _ in range(self.i):
                d.append(e % q); e //= q
            return d
        def encE(elt):
            if self.i == 1: return int(elt)
            return sum(int(c) * q ** j for j, c in enumerate(elt.polynomial().list()))
        if self.i == 1:
            ref = np.array([[(int(a) * int(b)) % q, (int(a) + int(b)) % q, (int(a) ** q) % q,
                             0 if a == 0 else pow(int(a), -1, q)] for a, b in zip(t, u)], dtype=np.int64)
        else:
            ref = np.array([[encE(K(dec(a)) * K(dec(b))), encE(K(dec(a)) + K(dec(b))), encE(K(dec(a)) ** q),
                             0 if a == 0 else encE(K(dec(a)) ** -1)] for a, b in zip(t, u)], dtype=np.int64)
        got = np.stack([self.M(t, u), self.add(t, u), self.frob(t), np.where(t == 0, 0, self.inv(np.where(t == 0, 1, t)))], axis=1)
        if not np.array_equal(ref, got):
            bad = np.nonzero((ref != got).any(axis=1))[0]
            raise RuntimeError("field table self-test failed for Q=%d at %s" % (Q, bad[:5]))
        self.Ksage = K

    # ---- elementwise ops on int64 arrays (or F_q constants as python ints) ----
    def M(self, x, y):
        xc, yc = _c(x), _c(y)
        if xc:
            if x == 0: return 0
            if x == 1: return y
        if yc:
            if y == 0: return 0
            if y == 1: return x
        if xc and yc: return int((int(x) * int(y)) % self.q)
        if xc: return self.smul(int(x), y)
        if yc: return self.smul(int(y), x)
        return self.EXTE[self.LOG[x] + self.LOG[y]]
    def A(self, x, y):
        if _c(x): x, y = y, x
        if _c(y):
            if y == 0: return x
            if _c(x): return int((int(x) + int(y)) % self.q)
            return self.addc(x, int(y))
        return self.add(x, y)
    def S(self, x, y):
        if _c(y): return self.A(x, (-int(y)) % self.q)
        if _c(x):
            return self.neg(y) if x == 0 else self.addc(y, int(x))
        return self.add(x, self.neg(y))
    def dec(self, a):
        return (a[:, None] // self.POW) % self.q
    def enc(self, d):
        return (d * self.POW).sum(axis=1)
    def add(self, x, y):
        if self.i == 1: return (x + y) % self.q
        return self.enc((self.dec(x) + self.dec(y)) % self.q)
    def addc(self, x, c):
        if c == 0: return x
        if self.i == 1: return (x + c) % self.q
        d = self.dec(x); d[:, 0] += c; d %= self.q
        return self.enc(d)
    def smul(self, k, x):
        k %= self.q
        if k == 1: return x
        if k == 0: return np.zeros_like(x)
        if self.i == 1: return (x * k) % self.q
        d = self.dec(x); d *= k; d %= self.q
        return self.enc(d)
    def neg(self, x):
        if self.i == 1: return (-x) % self.q
        d = self.dec(x); d *= -1; d %= self.q
        return self.enc(d)
    def frob(self, x):            # x -> x^q
        if _c(x): return int(x)
        return self.FR[self.LOG[x]]
    def inv(self, x):             # x nonzero array
        return self.INVT[self.LOG[x]]
    def chi(self, x):             # Legendre character of a nonzero array: +1 / -1 (int arrays)
        return 1 - 2 * (self.LOG[x] & 1)

# ---------------- polynomials of degree <= 2 over F_Q, modulo g = x^3 + a x^2 + b x + c ----------------
# a polynomial is a list [c0, c1, c2] whose entries are arrays or F_q constants (python ints)
def pmul(tf, h, k, red):
    a, b, c, ac, abmc, a2mb = red
    M, A = tf.M, tf.A
    h0, h1, h2 = h; k0, k1, k2 = k
    p0 = M(h0, k0)
    p1 = A(M(h0, k1), M(h1, k0))
    p2 = A(A(M(h0, k2), M(h1, k1)), M(h2, k0))
    p3 = A(M(h1, k2), M(h2, k1))
    p4 = M(h2, k2)
    r0 = A(A(p0, tf.S(0, M(c, p3))), M(ac, p4))
    r1 = A(A(p1, tf.S(0, M(b, p3))), M(abmc, p4))
    r2 = A(A(p2, tf.S(0, M(a, p3))), M(a2mb, p4))
    return [r0, r1, r2]

def pscale(tf, s, k):            # s * (k0 + k1 x + k2 x^2), s an element (array or const)
    return [tf.M(s, k[0]), tf.M(s, k[1]), tf.M(s, k[2])]

def xpow_mod(tf, n, red):
    """x^n mod g."""
    r = [1, 0, 0]; b = [0, 1, 0]
    while n:
        if n & 1: r = pmul(tf, r, b, red)
        n >>= 1
        if n: b = pmul(tf, b, b, red)
    return r

def count_roots_vec(tf, A3, A2, A1, A0):
    """Vectorised: A3,A2,A1,A0 int64 arrays (A3 all nonzero).  Returns int64 array with the number of distinct
    roots in P^1(F_Q) of the binary cubic A3 mu^3 + A2 mu^2 z + A1 mu z^2 + A0 z^3."""
    q, i = tf.q, tf.i
    M, A, S = tf.M, tf.A, tf.S
    i3 = tf.inv(A3)
    a = M(A2, i3); b = M(A1, i3); c = M(A0, i3)
    aa = M(a, a); ab = M(a, b); ac = M(a, c)
    red = (a, b, c, ac, S(ab, c), S(aa, b))
    X1 = xpow_mod(tf, q, red)              # x^q mod g
    X2 = pmul(tf, X1, X1, red)             # x^{2q} mod g
    h = X1
    for _ in range(i - 1):                 # h -> h^q = h0^q + h1^q X1 + h2^q X2
        t1 = pscale(tf, tf.frob(h[1]), X1)
        t2 = pscale(tf, tf.frob(h[2]), X2)
        h0 = tf.frob(h[0])
        h = [A(h0, A(t1[0], t2[0])), A(t1[1], t2[1]), A(t1[2], t2[2])]
    R = h                                  # R = x^Q mod g
    R2 = pmul(tf, R, R, red)
    tr = A(A(1, R[1]), R2[2])              # Tr(M) = 1 + [x]R + [x^2]R^2
    b2 = M(b, b); b3 = M(b2, b); a3 = M(aa, a); c2 = M(c, c); abc = M(ab, c)
    disc = A(A(A(M(aa, b2), tf.smul(-4, b3)), tf.smul(-4, M(a3, c))), A(tf.smul(-27, c2), tf.smul(18, abc)))
    if q == 3:
        triple = (a == 0) & (b == 0)
    else:
        triple = (b == tf.smul(pow(3, -1, q), aa)) & (c == tf.smul(pow(27, -1, q), a3))
    sq = disc != 0
    # squarefree: sigma = id on A  <=>  R = x and R^2 = x^2  <=>  g splits (m = 3).  The trace equals 3 in F_Q
    # which is 0 in characteristic 3, so the split case must be detected directly.  Otherwise m = Tr(M) in {0,1}.
    split = (R[0] == 0) & (R[1] == 1) & (R[2] == 0) & (R2[0] == 0) & (R2[1] == 0) & (R2[2] == 1)
    bad = sq & ~split & ~((tr == 0) | (tr == 1))
    if bad.any():
        raise RuntimeError("trace formula gave a non-root-count value on %d rulings" % int(bad.sum()))
    m = np.where(sq, np.where(split, 3, tr), np.where(triple, 1, 2)).astype(np.int64)
    return m

def roots_scalar(tf, A3, A2, A1, A0):
    """Number of distinct P^1(F_Q)-roots of one binary cubic (python ints)."""
    if A3 != 0:
        return int(count_roots_vec(tf, np.array([A3], dtype=np.int64), np.array([A2], dtype=np.int64),
                                   np.array([A1], dtype=np.int64), np.array([A0], dtype=np.int64))[0])
    if A2 != 0:
        a1 = np.array([A1], dtype=np.int64); a2 = np.array([A2], dtype=np.int64); a0 = np.array([A0], dtype=np.int64)
        D = tf.A(tf.M(a1, a1), tf.smul(-4, tf.M(a2, a0)))
        if D[0] == 0: return 2
        return 3 if (tf.LOG[D[0]] & 1) == 0 else 1
    if A1 != 0: return 2
    if A0 != 0: return 1
    raise RuntimeError("identically vanishing ruling polynomial")

# ---------------- curve counting ----------------
CHUNK = 1 << 19

def count_trigonal(tf, Cterms):
    """Cterms: dict {(j,k,n,l): coeff} for C(x,y,z,t) = sum coeff x^j y^k z^n t^l over F_q (coeff python int).
    Returns #C(F_Q) where Q = tf.Q.  (cone xy + t^2 = 0; x = s^2 mu, y = -r^2 mu, z = z, t = rs mu)"""
    return count_quadric_cubic(tf, Cterms, SUB_CONE)

# substitution of each projective variable by  sign * mu^a * z^b * r^c * s^d  with the ruling (r:s) and (mu:z) along it
SUB_CONE = {'x': (1, 0, 0, 2, 1), 'y': (1, 0, 2, 0, -1), 'z': (0, 1, 0, 0, 1), 't': (1, 0, 1, 1, 1)}
# smooth quadric xy - zt = 0 via Segre: (x:y:z:t) = (u s : v t : v s : u t), ruling (u:v) = (r:s)
SUB_SMOOTH = {'x': (1, 0, 1, 0, 1), 'y': (0, 1, 0, 1, 1), 'z': (1, 0, 0, 1, 1), 't': (0, 1, 1, 0, 1)}

def count_quadric_cubic(tf, Cterms, sub):
    """#C(F_Q) for a cubic C on a quadric covered by lines: with (r:s) the ruling and (mu:z) the coordinate along it,
    each variable x,y,z,t is replaced by sign*mu^a z^b r^c s^d according to `sub`."""
    q, Q = tf.q, tf.Q
    order = 'xyzt'
    acc = {}
    maxdeg = 0
    for e, c in Cterms.items():
        c = int(c)
        if c % q == 0:
            continue
        mu_e = r_e = s_e = 0; sign = 1
        for var, ex in zip(order, e):
            if ex:
                a, b, cc, d, sg = sub[var]
                mu_e += ex * a; r_e += ex * cc; s_e += ex * d; sign *= sg ** ex
        key = (r_e, s_e)
        d_ = acc.setdefault(mu_e, {})
        d_[key] = (d_.get(key, 0) + sign * c) % q
        maxdeg = max(maxdeg, r_e, s_e)
    if max(acc) > 3:
        raise ValueError("substitution is not linear along the ruling")
    total = 0
    for lo in range(0, Q + 1, CHUNK):
        hi = min(Q + 1, lo + CHUNK)
        n = hi - lo
        RR = np.arange(lo, hi, dtype=np.int64)          # r for (r:1)
        SS = np.ones(n, dtype=np.int64)
        if hi == Q + 1:
            RR[n - 1] = 1; SS[n - 1] = 0                # the ruling (1:0)
        RP = [1]; SP = [1]
        for m in range(1, maxdeg + 1):
            RP.append(tf.M(RP[-1], RR)); SP.append(tf.M(SP[-1], SS))
        Ac = [np.zeros(n, dtype=np.int64) for _ in range(4)]
        for m, d_ in acc.items():
            for (a, b), c in d_.items():
                if c == 0:
                    continue
                mon = tf.M(SP[b], RP[a])
                if _c(mon):
                    mon = np.full(n, int(mon), dtype=np.int64)
                Ac[m] = tf.A(Ac[m], tf.smul(c, mon))
        A3, A2, A1, A0 = Ac
        deg = np.nonzero(A3 == 0)[0]
        if deg.size:
            for t in deg:
                total += roots_scalar(tf, int(A3[t]), int(A2[t]), int(A1[t]), int(A0[t]))
            keep = A3 != 0
            A3, A2, A1, A0 = A3[keep], A2[keep], A1[keep], A0[keep]
        if A3.size:
            total += int(count_roots_vec(tf, A3, A2, A1, A0).sum())
    return total

def count_hyperelliptic(tf, fcoef):
    """fcoef: [f_0, ..., f_9] with f_9 = 1 (monic).  Returns 1 + sum_x (1 + chi(f(x))) over x in F_Q."""
    q, Q = tf.q, tf.Q
    assert fcoef[9] == 1
    total = 0
    for lo in range(0, Q, CHUNK):
        hi = min(Q, lo + CHUNK)
        X = np.arange(lo, hi, dtype=np.int64)
        acc = np.ones(hi - lo, dtype=np.int64)
        for m in range(8, -1, -1):
            acc = tf.M(acc, X)
            acc = tf.addc(acc, int(fcoef[m]))
        nz = acc != 0
        L = tf.LOG[acc[nz]]
        total += int(nz.sum()) - 2 * int((L & 1).sum())
    return 1 + Q + total

# ---------------- Weil polynomials ----------------
def weil_from_counts(q, counts):
    """counts = [#C(F_q), ..., #C(F_{q^4})].  Returns (e1, e2, e3, e4) as ints; raises if not integral."""
    S = [q ** i + 1 - counts[i - 1] for i in range(1, 5)]
    e = [1]
    for k in range(1, 5):
        num = sum((-1) ** (i - 1) * e[k - i] * S[i - 1] for i in range(1, k + 1))
        if num % k:
            raise ArithmeticError("Newton identity not integral at k=%d" % k)
        e.append(num // k)
    return tuple(e[1:])

def weil_coeff_list(q, e):
    """Coefficients a_0..a_8 of  x^8 - e1 x^7 + e2 x^6 - e3 x^5 + e4 x^4 - q e3 x^3 + q^2 e2 x^2 - q^3 e1 x + q^4
    (functional equation a_k = q^{4-k} a_{8-k})."""
    e1, e2, e3, e4 = e
    return [1, -e1, e2, -e3, e4, -q * e3, q * q * e2, -q ** 3 * e1, q ** 4]

def weil_power_sums(q, e, nmax):
    """S_i = sum_j alpha_j^i for i = 1..nmax (exact integers) from the Weil polynomial via Newton's identities.
    Elementary symmetric functions: e_k = (-1)^k a_k, with a_k = q^(k-4) a_(8-k) for k >= 4, hence
    e5 = q e3, e6 = q^2 e2, e7 = q^3 e1, e8 = q^4."""
    e1, e2, e3, e4 = e
    es = [1, e1, e2, e3, e4, q * e3, q * q * e2, q ** 3 * e1, q ** 4] + [0] * (nmax + 1)
    S = [0]
    for k in range(1, nmax + 1):
        val = k * es[k] - sum((-1) ** (i - 1) * es[k - i] * S[i] for i in range(1, k))
        S.append((-1) ** (k - 1) * val)
    return S[1:]

def weil_predicted_counts(q, e, ilist):
    Sp = weil_power_sums(q, e, max(ilist))
    return [q ** i + 1 - Sp[i - 1] for i in ilist]

def weil_poly_sage(q, e):
    from sage.all import PolynomialRing, ZZ
    R = PolynomialRing(ZZ, 'x')
    return R(weil_coeff_list(q, e)[::-1])

def weil_checks(q, e, tol=1e-6):
    """Consistency checks for a genus-4 Weil polynomial: Hasse-Weil bounds |S_i| <= 2g q^(i/2) = 8 q^(i/2) for
    i = 1..4 (note: 8 Frobenius eigenvalues, so the trace bound is 8 sqrt(q), not 4 sqrt(q)); all complex roots
    on the circle |alpha| = sqrt(q); reducibility over Z."""
    from sage.all import ZZ, CC, RR
    out = {}
    S = weil_power_sums(q, e, 4)
    out['bounds_S'] = all(abs(s) <= 8 * RR(q) ** (RR(i) / 2) + RR(1e-9) for i, s in enumerate(S, 1))
    P = weil_poly_sage(q, e)
    rts = P.roots(CC)
    out['all_roots_abs_sqrt_q'] = all(abs(abs(z) - RR(q).sqrt()) < tol * RR(q).sqrt() for z, _ in rts) and sum(m for _, m in rts) == 8
    out['reducible'] = not P.is_irreducible()
    return out

# ---------------- LMFDB reference table ----------------
def load_lmfdb_g4(path, q):
    """Rows of avfq_smallq.tsv for genus g and field size q: list of dicts with keys label, a (coefficient list
    a_0..a_8 of the Weil polynomial), e = (e1,e2,e3,e4), hyp, jac (int or None), simple."""
    import csv
    rows = []
    with open(path, 'r') as fh:
        rd = csv.DictReader(fh, delimiter='\t')
        for r in rd:
            if r['g'] != '4' or r['q'] != str(q):
                continue
            toks = r['poly_str'].split()
            a = [decode_coeff(t) for t in toks]
            assert a[0] == 1 and len(a) == 9, r['poly_str']
            e = (-a[1], a[2], -a[3], a[4])
            assert a[5] == -q * e[2] and a[6] == q * q * e[1] and a[7] == -q ** 3 * e[0] and a[8] == q ** 4, r['poly_str']
            def I(v):
                try: return int(v)
                except Exception: return None
            rows.append({'label': r['label'], 'a': a, 'e': e, 'hyp': I(r['hyp_count']), 'jac': I(r['jacobian_count']),
                         'simple': r['is_simple']})
    return rows

def decode_coeff(tok):
    """LMFDB poly_str token.  The local TSV stores plain integers (e.g. '1 0 0 0 -9 0 0 0 625'), so the letter
    code is only a fallback: single letter z=-1, y=-2, ..., a=-26 (as stated in the task); two-letter codes for
    |v|>26 are NOT verified against LMFDB (never exercised on this data)."""
    try:
        return int(tok)
    except ValueError:
        pass
    letters = 'abcdefghijklmnopqrstuvwxyz'
    if len(tok) == 1:
        return -(26 - letters.index(tok))
    v1 = 26 - letters.index(tok[0])
    v2 = letters.index(tok[1])
    return -(26 * v1 + v2 + 1)
