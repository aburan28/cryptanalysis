"""field.py -- F_{q^2} = F_q[i]/(i^2+1) for prime q ≡ 3 (mod 4).  Genus-4 walk finite-field core.

Element: x + y*i  with x,y in F_q (i^2 = -1; i is the canonical generator of mu_4).
Group order N = q^2 - 1; 8 | N for every odd q, so mu_8 (and mu_4) live in F_{q^2}:
the structure-change multipliers kappa of impl_m4 are 8th roots of unity and are
representable here.  -1 = i^2 is a SQUARE, hence every square root of a fourth power
is itself a square and fourth roots are two successive square roots (validated in tests).

No discrete logs; square roots by Tonelli-Shanks in the cyclic group F_{q^2}^*;
fourth roots via exponentiation criteria + square roots.
"""

# ----------------------------------------------------------------------
# primality (deterministic Miller-Rabin for q < 3.3e24)
_MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def is_prime(n):
    if n < 2:
        return False
    for p in _MR_BASES:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _MR_BASES:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = pow(x, 2, n)
            if x == n - 1:
                break
        else:
            return False
    return True


class Fq2:
    """Element x + y*i of F_{q^2} = F_q[i]/(i^2+1).  Immutable value object."""
    __slots__ = ("x", "y", "f")

    def __init__(self, x, y, f):
        self.x = x
        self.y = y
        self.f = f

    # ---- arithmetic (field-agnostic int overloads kept minimal) ----
    def __add__(self, o):
        if isinstance(o, int) and o == 0:
            return self
        q = self.f.q
        return Fq2((self.x + o.x) % q, (self.y + o.y) % q, self.f)

    __radd__ = __add__

    def __sub__(self, o):
        q = self.f.q
        if isinstance(o, int) and o == 0:
            return self
        return Fq2((self.x - o.x) % q, (self.y - o.y) % q, self.f)

    def __rsub__(self, o):          # 0 - self
        assert isinstance(o, int) and o == 0
        q = self.f.q
        return Fq2((-self.x) % q, (-self.y) % q, self.f)

    def __neg__(self):
        q = self.f.q
        return Fq2((-self.x) % q, (-self.y) % q, self.f)

    def __mul__(self, o):
        q = self.f.q
        if isinstance(o, int):      # small-int scalar (signs, 2, ...)
            if o == -1:
                return -self
            return Fq2((self.x * o) % q, (self.y * o) % q, self.f)
        x1, y1, x2, y2 = self.x, self.y, o.x, o.y
        # (x1 + y1 i)(x2 + y2 i) = (x1 x2 - y1 y2) + (x1 y2 + y1 x2) i
        return Fq2((x1 * x2 - y1 * y2) % q, (x1 * y2 + y1 * x2) % q, self.f)

    __rmul__ = __mul__

    def __truediv__(self, o):
        return self * o.inverse()

    def __pow__(self, e):
        if e < 0:
            return self.inverse() ** (-e)
        r = self.f.one
        b = self
        while e:
            if e & 1:
                r = r * b
            b = b * b
            e >>= 1
        return r

    def __eq__(self, o):
        if isinstance(o, int) and o == 0:
            return self.x == 0 and self.y == 0
        if isinstance(o, Fq2):
            return self.x == o.x and self.y == o.y
        return False

    def __hash__(self):
        return hash((self.x, self.y))

    def __bool__(self):
        return self.x != 0 or self.y != 0

    def __repr__(self):
        if self.y == 0:
            return "Fq2(%d)" % self.x
        return "Fq2(%d+%d*i)" % (self.x, self.y)

    def conj(self):
        """x - y*i (the q-th power Frobenius)."""
        return Fq2(self.x, (-self.y) % self.f.q, self.f)

    def norm(self):
        """x^2 + y^2 in F_q, as an int in [0,q)."""
        return (self.x * self.x + self.y * self.y) % self.f.q

    def is_zero(self):
        return self.x == 0 and self.y == 0

    def inverse(self):
        q = self.f.q
        n = self.norm()
        if n == 0:
            raise ZeroDivisionError("inverse of 0 in F_{q^2}")
        ni = pow(n, q - 2, q)       # n != 0, Fermat
        return Fq2(self.x * ni % q, (-self.y) * ni % q, self.f)


class Fq2Field:
    """F_{q^2} = F_q[i]/(i^2+1), prime q ≡ 3 mod 4.  One instance per q."""

    def __init__(self, q):
        if not is_prime(q):
            raise ValueError("q=%d is not prime" % q)
        if q % 4 != 3:
            raise ValueError("q=%d not congruent to 3 mod 4 (i^2+1 must be irreducible)" % q)
        self.q = q
        self.N = q * q - 1          # order of F_{q^2}^*
        # N = 2^s * m with m odd  (s = 1 + v2(q+1) >= 3)
        self.s2, m = 0, self.N
        while m % 2 == 0:
            m //= 2
            self.s2 += 1
        self.m_odd = m
        self.zero = Fq2(0, 0, self)
        self.one = Fq2(1, 0, self)
        self.i = Fq2(0, 1, self)            # canonical generator of mu_4
        self._zeta8 = None
        self._nonsq = None
        self.inv2 = self.elt(1, 0) if q == 2 else self.from_int(pow(2, q - 2, q))
        self.inv16 = self.from_int(pow(16 % q, q - 2, q) if 16 % q else 0) if q != 2 else None

    # ---- constructors ----
    def elt(self, x, y):
        return Fq2(x % self.q, y % self.q, self)

    def from_int(self, x):
        return Fq2(x % self.q, 0, self)

    def rand(self, rng):
        return Fq2(rng.randrange(self.q), rng.randrange(self.q), self)

    # ---- roots of unity ----
    def zeta8(self):
        """Canonical generator of mu_8: the first element (lex on (x,y)) whose
        (N/8)-th power has order exactly 8.  Deterministic in q."""
        if self._zeta8 is None:
            e = self.N // 8
            q = self.q
            for x in range(q):
                for y in range(q):
                    if x == 0 and y == 0:
                        continue
                    g = Fq2(x, y, self) ** e
                    if (g ** 4) != self.one:        # order exactly 8 (g^8 = 1 always)
                        self._zeta8 = g
                        return g
            raise AssertionError("no element of order 8 in F_{%d^2}" % q)
        return self._zeta8

    def zeta8_pow(self, e):
        """zeta8^e for e in Z/8 (structure-change multiplier from an exponent)."""
        return self.zeta8() ** (e % 8)

    # ---- squares / square roots ----
    def is_square(self, x):
        if x.is_zero():
            return True
        return (x ** (self.N // 2)) == self.one

    def _nonsquare(self):
        if self._nonsq is None:
            e = self.N // 2
            for x in range(self.q):
                for y in range(self.q):
                    if x == 0 and y == 0:
                        continue
                    z = Fq2(x, y, self)
                    if (z ** e) == -self.one:
                        self._nonsq = z
                        return z
            raise AssertionError("no non-residue found (impossible)")
        return self._nonsq

    def sqrt(self, x):
        """A square root of x (Tonelli-Shanks in F_{q^2}^*), or None if x is a
        non-square.  x == 0 -> 0.  The returned root is deterministic in (x, q)."""
        if x.is_zero():
            return self.zero
        if not self.is_square(x):
            return None
        m, s = self.m_odd, self.s2
        c = self._nonsquare() ** m             # order 2^s
        r = x ** ((m + 1) // 2)
        t = x ** m
        one = self.one
        while t != one:
            # least i, 1 <= i < s, with t^(2^i) == 1
            i, t2 = 1, t * t
            while t2 != one:
                t2 = t2 * t2
                i += 1
            b = c ** (1 << (s - i - 1))
            s = i
            c = b * b
            t = t * c
            r = r * b
        assert (r * r) == x
        return r

    def all_sqrt(self, x):
        if x.is_zero():
            return [self.zero]
        r = self.sqrt(x)
        if r is None:
            return []
        return [r, -r]

    # ---- fourth powers / fourth roots ----
    def is_fourth_power(self, x):
        """x != 0 is a fourth power iff x^(N/4) == 1 (4 | N).  0 -> True."""
        if x.is_zero():
            return True
        return (x ** (self.N // 4)) == self.one

    def all_roots4(self, x):
        """All 4th roots of x in F_{q^2}: [] (0 roots) if x is a nonzero non-4th-power,
        [0] if x == 0, else exactly 4 roots {s, s*i, -s, -s*i} with s^4 = x.
        (Counts are 0/1/4: 4 | N, so r^4 = x has 0 or 4 solutions for x != 0.)
        Since -1 = i^2 is a square, every square root of a fourth power is a square,
        so two successive sqrt calls succeed whenever x is a fourth power."""
        if x.is_zero():
            return [self.zero]
        if not self.is_fourth_power(x):
            return []
        r = self.sqrt(x)                        # exists (4th power => square)
        s = self.sqrt(r)                        # exists: +-r are both squares
        assert s is not None and (s ** 4) == x
        i = self.i
        return [s, s * i, -s, -s * i]

    def fourth_root(self, x):
        """A single fourth root (the canonical one, s = sqrt(sqrt(x))), or None."""
        roots = self.all_roots4(x)
        return roots[0] if roots else None
