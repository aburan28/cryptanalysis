"""Core library: small finite fields, genus-2 hyperelliptic utilities over F_q,
Richelot (2,2)-isogenies, and (2,2)-isogeny graph machinery.  Pure python.

Conventions:
  * Polynomials are lists of coefficients LOW-to-HIGH over a field-ops object.
  * A binary quadratic "splitting factor" is a triple (a,b,c) meaning a*x^2+b*x+c
    (a may be 0: linear factor = the pair {root, infinity}).
  * Curves are y^2 = F(x) with F squarefree of degree 5 or 6 over F_q.
"""
import itertools
from math import gcd

# ---------------------------------------------------------------- fields

class PrimeField:
    """F_q with int elements."""
    def __init__(self, q):
        q = int(q)
        self.q = q; self.k = 1; self.one = 1 % q; self.zero = 0
    def add(self, a, b): return (a + b) % self.q
    def sub(self, a, b): return (a - b) % self.q
    def neg(self, a): return (-a) % self.q
    def mul(self, a, b): return (a * b) % self.q
    def inv(self, a): return pow(a, self.q - 2, self.q)
    def div(self, a, b): return (a * pow(b, self.q - 2, self.q)) % self.q
    def from_int(self, n): return n % self.q
    def int_of(self, a): return a % self.q
    def is_const(self, a): return True          # every element is in F_q
    def is_square(self, a): return a % self.q == 0 or pow(a, (self.q-1)//2, self.q) == 1
    def char(self, a):
        if a % self.q == 0: return 0
        return 1 if pow(a, (self.q-1)//2, self.q) == 1 else -1
    def pow_(self, a, n): return pow(a, n, self.q)
    def frob(self, a): return a % self.q      # x -> x^q is the identity on F_q
    def eq(self, a, b): return a % self.q == b % self.q

def _poly_irreducible_over_Fq(m, q):
    """m: monic degree-k coeff list low-to-high over F_q (ints). Brute force."""
    k = len(m) - 1
    if k <= 1: return True
    for d in range(1, k // 2 + 1):
        for tail in itertools.product(range(q), repeat=d):
            c = list(tail) + [1]
            r = list(m)
            for pos in range(len(r) - 1, d - 1, -1):
                coef = r[pos]
                if coef:
                    for j in range(d + 1):
                        r[pos - d + j] = (r[pos - d + j] - coef * c[j]) % q
                r[pos] = 0
            if all(v % q == 0 for v in r[:d]):
                return False
    return True

class ExtField:
    """GF(q^k) = F_q[t]/(m(t)); elements are tuples of k ints (low-to-high)."""
    def __init__(self, q, k):
        assert k >= 1
        q, k = int(q), int(k)
        self.q, self.k = q, k
        if k == 1:
            self.mod = None
            self.one, self.zero = (1 % q,), (0,)
        else:
            # find a monic irreducible m of degree k
            self.mod = None
            for tail in itertools.product(range(q), repeat=k):
                m = list(tail) + [1]
                if _poly_irreducible_over_Fq(m, q):
                    self.mod = tuple(m); break
            assert self.mod is not None
            self.one, self.zero = self._emb(1), self._emb(0)
        self._char = None; self._frob = None
    def _emb(self, n):
        t = [0] * self.k; t[0] = n % self.q; return tuple(t)
    # ---- element arithmetic (tuples) ----
    def add(self, a, b): return tuple((x + y) % self.q for x, y in zip(a, b))
    def sub(self, a, b): return tuple((x - y) % self.q for x, y in zip(a, b))
    def neg(self, a): return tuple((-x) % self.q for x in a)
    def mul(self, a, b):
        q, k = self.q, self.k
        if self.mod is None:
            return ((a[0] * b[0]) % q,)
        c = [0] * (2 * k - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    c[i + j] = (c[i + j] + ai * bj) % q
        # reduce mod self.mod (monic degree k): mod coefficients low..high, mod[k]=1
        m = self.mod
        for pos in range(len(c) - 1, k - 1, -1):
            coef = c[pos]
            if coef:
                for j in range(k):
                    c[pos - k + j] = (c[pos - k + j] - coef * m[j]) % q
                c[pos] = 0
        return tuple(c[:k])
    def inv(self, a):
        Q = self.q ** self.k
        return self.pow_(a, Q - 2)
    def div(self, a, b): return self.mul(a, self.inv(b))
    def pow_(self, a, n):
        result = self.one; base = a; n = int(n)
        while n:
            if n & 1: result = self.mul(result, base)
            base = self.mul(base, base); n >>= 1
        return result
    def from_int(self, n): return self._emb(n)
    def int_of(self, a):
        assert self.is_const(a); return a[0] % self.q
    def is_const(self, a):
        return all(v == 0 for v in a[1:])
    def eq(self, a, b): return a == b
    def is_square(self, a):
        return self.char(a) >= 0
    def char(self, a):
        """quadratic character: 1 square, -1 nonsquare, 0 zero."""
        if all(v == 0 for v in a): return 0
        if self._char is None:
            Q = self.q ** self.k
            tab = {}
            for i in range(self.q ** self.k):
                e = tuple(int(d) for d in
                          _base(i, self.q, self.k))
                tab[e] = -1 if self.pow_(e, (Q - 1) // 2) != self.one else 1
            self._char = tab
        return self._char[a]
    def frob(self, a):
        """a -> a^q."""
        if self._frob is None:
            self._frob = {a: self.pow_(a, self.q) for a in iter_elements(self)}
        return self._frob[a]
    def in_subfield(self, a, d):
        """True if a lies in the subfield GF(q^d) (d must divide k)."""
        return self.pow_(a, self.q ** d) == a

def _base(i, q, k):
    """digits of i base q, padded to length k"""
    ds = []
    for _ in range(k):
        ds.append(i % q); i //= q
    return ds

def iter_elements(K):
    q, k = K.q, K.k
    if k == 1:
        for i in range(q): yield i
    else:
        for i in range(q ** k):
            yield tuple(_base(i, q, k))

def make_field(q, k):
    key = (q, k)
    if not hasattr(make_field, '_cache'):
        make_field._cache = {}
    if key not in make_field._cache:
        make_field._cache[key] = PrimeField(q) if k == 1 else ExtField(q, k)
    return make_field._cache[key]

# ---------------------------------------------------------------- polys over a field-ops object K

def pmul(K, p, r):
    if not p or not r: return []
    out = [K.zero] * (len(p) + len(r) - 1)
    for i, a in enumerate(p):
        if a != K.zero:
            for j, b in enumerate(r):
                out[i + j] = K.add(out[i + j], K.mul(a, b))
    return [c for c in _trim(K, out)]

def _trim(K, p):
    p = list(p)
    while p and p[-1] == K.zero: p.pop()
    return p

def padd(K, p, r):
    n = max(len(p), len(r)); out = []
    for i in range(n):
        a = p[i] if i < len(p) else K.zero
        b = r[i] if i < len(r) else K.zero
        out.append(K.add(a, b))
    return [c for c in _trim(K, out)]

def psub(K, p, r):
    n = max(len(p), len(r)); out = []
    for i in range(n):
        a = p[i] if i < len(p) else K.zero
        b = r[i] if i < len(r) else K.zero
        out.append(K.sub(a, b))
    return [c for c in _trim(K, out)]

def pscale(K, p, s):
    return [c for c in _trim(K, [K.mul(s, a) for a in p])]

def pderiv(K, p):
    out = []
    for i in range(1, len(p)):
        out.append(K.mul(K.from_int(i), p[i]))
    return [c for c in _trim(K, out)]

def peval(K, p, x):
    acc = K.zero
    for a in reversed(p): acc = K.add(K.mul(acc, x), a)
    return acc

def pdeg(p): return len(p) - 1

def pgcd(K, p, r):
    p, r = [c for c in _trim(K, p)], [c for c in _trim(K, r)]
    while r:
        p, r = r, pmod(K, p, r)
    return p

def pmod(K, p, r):
    p, r = list(p), list(r)
    if not r: raise ZeroDivisionError
    inv_lead = K.inv(r[-1])
    shift = len(r) - 1
    for pos in range(len(p) - 1, shift - 1, -1):
        coef = p[pos]
        if coef != K.zero:
            f = K.mul(coef, inv_lead)
            for j in range(len(r)):
                p[pos - shift + j] = K.sub(p[pos - shift + j], K.mul(f, r[j]))
        p[pos] = K.zero
    return [c for c in _trim(K, p)]

def ppowmod(K, p, n, m):
    """p^n mod m (n >= 0 integer)."""
    result = [K.one]
    base = pmod(K, p, m)
    while n:
        if n & 1: result = pmod(K, pmul(K, result, base), m)
        base = pmod(K, pmul(K, base, base), m)
        n >>= 1
    return result

def is_squarefree(K, p):
    if pdeg(p) < 1: return False
    d = pderiv(K, p)
    if not d: return False          # f' == 0: f is a p-th power, repeated roots
    g = pgcd(K, p, d)
    return len(g) <= 1              # gcd constant <=> squarefree

# ---------------------------------------------------------------- F_q helpers (int polys)

def rand_poly_at_deg(Fq, rng, deg):
    """random squarefree poly of exact degree deg over F_q (ints)."""
    while True:
        p = [rng.randrange(Fq.q) for _ in range(deg)] + [rng.randrange(1, Fq.q)]
        if is_squarefree(Fq, p): return p

def factor_degrees(Fq, f):
    """factorisation of squarefree f over F_q: list of irreducible factors
    (each as an int poly). Degrees <= 3 split by root-finding in F_{q^d};
    the leftover of degree 4,5,6 is irreducible."""
    q = Fq.q
    factors = []
    rest = list(f)
    # linear factors
    for x in range(q):
        if peval(Fq, rest, x) == 0:
            factors.append([(-x) % q, 1])
            rest = pdiv_exact(Fq, rest, [(-x) % q, 1])
    # quadratic / cubic factors
    for d in (2, 3):
        if pdeg(rest) == 0: break
        K = make_field(q, d)
        roots = _roots_in(Fq, rest, d)
        seen_orb = set()
        for r in roots:
            orb = [r]
            cur = K.frob(r)
            while cur != r:
                orb.append(cur); cur = K.frob(cur)
            if len(orb) == d:
                key = tuple(sorted(orb))
                if key in seen_orb: continue
                seen_orb.add(key)
                fac = orbit_to_poly(K, orb)
                factors.append(fac)
                rest = pdiv_exact(Fq, rest, fac)
    if pdeg(rest) > 0:
        assert 4 <= pdeg(rest) <= 6
        factors.append(rest)
    return factors

def pdiv_exact(Fq, p, d):
    """exact division of int polys."""
    p, d = list(p), list(d)
    assert p[-1] % Fq.q != 0
    inv_lead = Fq.inv(d[-1])
    q = []
    while len(p) >= len(d):
        coef = p[-1]
        f = Fq.mul(coef, inv_lead)
        q.insert(0, f)
        for j in range(len(d)):
            p[len(p) - len(d) + j] = Fq.sub(p[len(p) - len(d) + j], Fq.mul(f, d[j]))
        p.pop()
    assert all(v == 0 for v in p), "not exact"
    return [c for c in _trim(Fq, q)]

def _roots_in(Fq, p, d):
    """roots of int-poly p in GF(q^d), as ExtField tuples."""
    K = make_field(Fq.q, d)
    out = []
    for e in iter_elements(K):
        if peval(K, [K.from_int(c) for c in p], e) == K.zero:
            out.append(e)
    return out

def orbit_to_poly(K, orb):
    """product of (x - r) over orbit elements; coefficients back in F_q (ints)."""
    p = [K.one]
    for r in orb:
        p = pmul(K, p, [K.neg(r), K.one])
    return [K.int_of(c) for c in p]

def _xq_minus_x(Fq, K, d, rest):
    raise NotImplementedError  # unused

def all_roots_in(Fq, f):
    """All roots of the finite part of a squarefree quintic/sextic f over F_q,
    in GF(q^L) where L = lcm of irreducible factor degrees (L <= 6).
    Returns (K, roots, factors): roots is a list of K-elements (len = deg f)."""
    factors = factor_degrees(Fq, f)
    L = 1
    for fac in factors:
        L = L * (len(fac) - 1) // gcd(L, len(fac) - 1)
    assert L <= 6, L
    K = make_field(Fq.q, L)
    froots = []
    for e in iter_elements(K):
        if peval(K, [K.from_int(c) for c in f], e) == K.zero:
            froots.append(e)
    assert len(froots) == pdeg(f), (len(froots), pdeg(f))
    return K, froots, factors

# ---------------------------------------------------------------- point counts / Weil polynomials

def count_points(Fq, f, i):
    """#C(F_{q^i}) for C: y^2 = f(x), f squarefree deg 5 or 6 over F_q (int coeffs)."""
    Q = Fq.q ** i
    K = make_field(Fq.q, i)
    fp = [K.from_int(c) for c in f]
    tot = Q
    for e in iter_elements(K):
        v = peval(K, fp, e)
        c = K.char(v)
        tot += c   # 0 -> one point, 1 -> two, -1 -> none  (net +chi)
    if pdeg(f) == 6:
        lead = K.from_int(f[-1])
        tot += 2 if K.char(lead) == 1 else 0
    else:
        tot += 1
    return tot

def weil_poly_from_curve(Fq, f):
    """Returns (a1, a2) with charpoly of Frobenius on H^1 =
    T^4 - a1 T^3 + a2 T^2 - q a1 T + q^2, computed from #C(F_{q^i}), i=1..4.
    Integer arithmetic; asserts the functional equation."""
    q = Fq.q
    s = []
    for i in (1, 2, 3, 4):
        s.append(q ** i + 1 - count_points(Fq, f, i))
    s1, s2, s3, s4 = s
    e1 = s1
    e2 = (s1 * s1 - s2) // 2
    e3 = (s1 ** 3 - 3 * s1 * s2 + 2 * s3) // 6
    e4 = (s1 ** 4 - 6 * s1 ** 2 * s2 + 3 * s2 ** 2 + 8 * s1 * s3 - 6 * s4) // 24
    assert e3 == q * e1, (e1, e2, e3)
    assert e4 == q * q, (e1, e2, e3, e4)
    return (e1, e2), s

# ---------------------------------------------------------------- isomorphism orbits (curves over F_q)

def pgl2_elements(q):
    """representatives of PGL_2(F_q) as (A,B,C,D) with v(x)=(Ax+B)/(Cx+D)."""
    out = []
    seen = set()
    for A in range(q):
        for B in range(q):
            for C in range(q):
                for D in range(q):
                    if (A * D - B * C) % q == 0: continue
                    # canonical scalar: first nonzero entry = 1
                    v = (A, B, C, D)
                    for t in v:
                        if t % q:
                            inv = pow(t, q - 2, q)
                            v = tuple(x * inv % q for x in v)
                            break
                    if v not in seen:
                        seen.add(v); out.append(v)
    return out

def square_reps(q):
    """representatives of F_q^*/(F_q^*)^2 as e^2 values."""
    sq = sorted({(e * e) % q for e in range(1, q)})
    return sq

def transform_matrices(q):
    """list of 7x7 matrices M (row-major list of rows) acting on padded
    coefficient vectors (length 7, low..high) by
        T(F)(x) = s * sum_i F_i (Ax+B)^i (Cx+D)^{6-i}.
    Indexed by (v, s)."""
    mats = []
    for (A, B, C, D) in pgl2_elements(q):
        for s in square_reps(q):
            rows = [[0] * 7 for _ in range(7)]
            # basis vector e_i (coeff 1 at degree i) maps to s*(Ax+B)^i (Cx+D)^{6-i}
            for i in range(7):
                p1 = poly_affine_pow(q, A, B, i)        # (Ax+B)^i, low..high
                p2 = poly_affine_pow(q, C, D, 6 - i)    # (Cx+D)^{6-i}
                prod = _ipmul(q, p1, p2)
                for d, c in enumerate(prod):
                    rows[d][i] = (rows[d][i] + s * c) % q
            mats.append(((A, B, C, D), s, rows))
    return mats

def poly_affine_pow(q, A, B, i):
    p = [1]
    base = [B % q, A % q]
    for _ in range(i):
        p = _ipmul(q, p, base)
    return p

def _ipmul(q, p, r):
    out = [0] * (len(p) + len(r) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(r):
                out[i + j] = (out[i + j] + a * b) % q
    return out

def apply_mat(q, mat, vec7):
    out = []
    for row in mat:
        acc = 0
        for m, v in zip(row, vec7):
            if m and v: acc = (acc + m * v) % q
        out.append(acc)
    return tuple(out)

def canon_and_orbits(q, mats=None):
    """Enumerate all squarefree quintic/sextic polys over F_q up to the
    (PGL_2 x squares) action. Returns dict canon_tuple7 -> orbit size."""
    if mats is None: mats = transform_matrices(q)
    Fq = PrimeField(q)
    seen = set()
    classes = {}
    all_vecs = []
    for deg in (5, 6):
        for lead in range(1, q):
            for rest in itertools.product(range(q), repeat=deg):
                vec = list(rest) + [lead] + ([0] if deg == 5 else [])
                if not is_squarefree(Fq, vec): continue
                all_vecs.append(tuple(vec))
    for vec in all_vecs:
        if vec in seen: continue
        orbit = set()
        for (_, _, mat) in mats:
            w = apply_mat(q, mat, vec)
            orbit.add(w)
        c = min(orbit)
        classes[c] = len(orbit)
        seen |= orbit
    assert seen == set(all_vecs), "orbits did not cover enumeration"
    return classes

# ---------------------------------------------------------------- Richelot

def cross3(K, u, v):
    """cross product of coefficient triples (a,b,c)."""
    a1, b1, c1 = u; a2, b2, c2 = v
    return (K.sub(K.mul(b1, c2), K.mul(c1, b2)),
            K.sub(K.mul(c1, a2), K.mul(a1, c2)),
            K.sub(K.mul(a1, b2), K.mul(b1, a2)))

def bez3(K, u, v):
    """Bezoutian quadratic of two binary quadratics (poly convention
    (a,b,c) = a x^2 + b x + c):
        Bez(u,v) = (u_a v_b - u_b v_a, 2(u_a v_c - u_c v_a), u_b v_c - u_c v_b)
    Equivalently (cross[2], -2*cross[1], cross[0]) of the raw cross product.
    Validated: these are the Richelot codomain quadratics."""
    a1, b1, c1 = u; a2, b2, c2 = v
    return (K.sub(K.mul(a1, b2), K.mul(b1, a2)),
            K.mul(K.sub(K.mul(a1, c2), K.mul(c1, a2)), K.from_int(2)),
            K.sub(K.mul(b1, c2), K.mul(c1, b2)))

def det3(K, r1, r2, r3):
    a, b, c = r1; d, e, f = r2; g, h, i = r3
    t = K.add(K.add(K.mul(K.mul(a, e), i), K.mul(K.mul(b, f), g)), K.mul(K.mul(c, d), h))
    s = K.add(K.add(K.mul(K.mul(c, e), g), K.mul(K.mul(a, f), h)), K.mul(K.mul(b, d), i))
    return K.sub(t, s)

def richelot_g(K, f1, f2, f3):
    """VALIDATED Richelot quadratics (Bezoutians) and delta for the splitting
    f1 f2 f3:  g_k = Bez(f_i, f_j) with {i,j,k} = {1,2,3}."""
    g1 = bez3(K, f2, f3)
    g2 = bez3(K, f1, f3)
    g3 = bez3(K, f1, f2)
    delta = det3(K, f1, f2, f3)
    return (g1, g2, g3), delta

def richelot_codomain(K, f1, f2, f3):
    """Codomain sextic of the Richelot isogeny with kernel
    <[P1-P2],[P3-P4]> (pairs = root pairs of f1, f2, f3):
        y^2 = g1 g2 g3 / delta        (g_k = Bezoutians; validated)
    Returns (sextic list low..high over K, delta, (g1,g2,g3)),
    or (None, delta, g's) if delta = 0 (codomain splits as a product
    of elliptic curves - no edge)."""
    (g1, g2, g3), delta = richelot_g(K, f1, f2, f3)
    if delta == K.zero:
        return None, delta, (g1, g2, g3)
    lam = K.inv(delta)
    sext = [K.one]
    for g in (g1, g2, g3):
        sext = pmul(K, sext, list(g))
    sext = pscale(K, sext, lam)
    return sext, delta, (g1, g2, g3)

# ---------------------------------------------------------------- synthemes

def synthemes():
    """the 15 pair partitions of {0..5}"""
    out = []
    def rec(remaining, pairs):
        if not remaining:
            out.append(tuple(pairs)); return
        i = remaining[0]
        for j in remaining[1:]:
            rest = [t for t in remaining if t != i and t != j]
            rec(rest, pairs + [frozenset((i, j))])
    rec(list(range(6)), [])
    assert len(out) == 15
    return out

SYNTHEMES = synthemes()

def stable_synthemes(rho):
    """rho: permutation list, rho[i] = image of branch point i.
    Returns (stable, splittable): lists of syntheme indices."""
    stable, splitt = [], []
    for si, syn in enumerate(SYNTHEMES):
        img = {frozenset((rho[i], rho[j])) for (i, j) in (tuple(s) for s in syn)}
        if img == set(syn):
            stable.append(si)
            if all(frozenset((rho[i], rho[j])) == frozenset((i, j))
                   for (i, j) in (tuple(s) for s in syn)):
                splitt.append(si)
    return stable, splitt

def expected_stable_by_type():
    """hand-derived table: cycle type (partition of 6, sorted desc) ->
    (#stable synthemes, #splittable).  Burnside check: sum over conjugacy
    classes of (#elements * stable) = 720."""
    tab = {
        (1,1,1,1,1,1): (15,15), (2,1,1,1,1): (3,3), (2,2,1,1): (3,1),
        (2,2,2): (7,1), (3,1,1,1): (0,0), (3,2,1): (0,0), (3,3): (3,0),
        (4,1,1): (1,0), (4,2): (1,0), (5,1): (0,0), (6,): (1,0),
    }
    return tab
