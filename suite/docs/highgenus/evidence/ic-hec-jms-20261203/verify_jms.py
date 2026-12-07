#!/usr/bin/env python3
"""Independent check of an `ic.hec.run/v1` report on a JMS genus-31 curve.

Shares no code with the Rust engine: F_{2^k} arithmetic on integers, Cantor's
algorithm in Koblitz's characteristic-2 form, written from the textbook
formulas. For a report it checks:

  1. the curve: the report's h equals the JMS curve of jms_curves.py, taken to
     the monic model X = c x, Y = c^g y when lead(f) = c != 1;
  2. D1 and D2 are reduced divisors: u monic, deg v < deg u <= g, and
     u | v^2 + h v + f;
  3. D1 != 0, r D1 = 0, r D2 = 0 (r the prime of Table 1);
  4. k D1 = D2 for the recovered k, and k equals the planted k when there is one;
  5. for a --challenge report, seed_sha256 = SHA-256("ic.hec.challenge/v1\\n" + label).

    python3 -I verify_jms.py C124 c124-run.json [c124-challenge.json ...]
"""
import hashlib
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from jms_curves import CURVES, MOD, coeffs  # noqa: E402

G = 31


class Field:
    def __init__(self, k):
        self.k = k
        self.q = 1 << k
        m = MOD[k]
        self.mul_t = [[0] * self.q for _ in range(self.q)]
        for a in range(self.q):
            for b in range(self.q):
                r, x, y = 0, a, b
                while y:
                    if y & 1:
                        r ^= x
                    y >>= 1
                    x <<= 1
                    if x >> k & 1:
                        x ^= m
                self.mul_t[a][b] = r
        self.inv_t = [0] * self.q
        for a in range(1, self.q):
            for b in range(1, self.q):
                if self.mul_t[a][b] == 1:
                    self.inv_t[a] = b

    def mul(self, a, b):
        return self.mul_t[a][b]

    def inv(self, a):
        assert a != 0
        return self.inv_t[a]

    def pow(self, a, e):
        r = 1
        for _ in range(e):
            r = self.mul(r, a)
        return r


def trim(p):
    while p and p[-1] == 0:
        p.pop()
    return p


class PolyRing:
    def __init__(self, F):
        self.F = F

    def add(self, a, b):
        n = max(len(a), len(b))
        return trim([(a[i] if i < len(a) else 0) ^ (b[i] if i < len(b) else 0) for i in range(n)])

    def mul(self, a, b):
        if not a or not b:
            return []
        m = self.F.mul_t
        out = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            if x:
                row = m[x]
                for j, y in enumerate(b):
                    if y:
                        out[i + j] ^= row[y]
        return trim(out)

    def scale(self, a, c):
        return trim([self.F.mul(c, x) for x in a])

    def divmod(self, a, b):
        assert b, "division by zero"
        a = list(a)
        db = len(b) - 1
        il = self.F.inv(b[-1])
        q = [0] * max(len(a) - db, 0)
        for i in range(len(a) - 1, db - 1, -1):
            c = a[i]
            if c:
                t = self.F.mul(c, il)
                q[i - db] = t
                for j, y in enumerate(b):
                    if y:
                        a[i - db + j] ^= self.F.mul(t, y)
        return trim(q), trim(a[:db] if db > 0 else [])

    def mod(self, a, b):
        return self.divmod(a, b)[1]

    def monic(self, a):
        return self.scale(a, self.F.inv(a[-1]))

    def xgcd(self, a, b):
        # returns (d, s, t) with d = s a + t b, d monic (or zero)
        r0, r1 = list(a), list(b)
        s0, s1 = [1], []
        t0, t1 = [], [1]
        while r1:
            q, r = self.divmod(r0, r1)
            r0, r1 = r1, r
            s0, s1 = s1, self.add(s0, self.mul(q, s1))
            t0, t1 = t1, self.add(t0, self.mul(q, t1))
        if not r0:
            return [], [], []
        il = self.F.inv(r0[-1])
        return self.scale(r0, il), self.scale(s0, il), self.scale(t0, il)


class Jacobian:
    """y^2 + h y = f, char 2, deg f = 2g + 1 monic; Mumford pairs (u, v)."""

    def __init__(self, F, f, h, g):
        self.F, self.R = F, PolyRing(F)
        self.f, self.h, self.g = trim(list(f)), trim(list(h)), g
        self.zero = ([1], [])

    def valid(self, D):
        u, v = D
        R = self.R
        if not u or u[-1] != 1 or len(u) - 1 > self.g or len(v) >= len(u):
            return False
        w = R.add(R.add(R.mul(v, v), R.mul(self.h, v)), self.f)
        return R.mod(w, u) == []

    def reduce(self, u, v):
        R = self.R
        while len(u) - 1 > self.g:
            num = R.add(R.add(self.f, R.mul(self.h, v)), R.mul(v, v))
            u2, rem = R.divmod(num, u)
            assert rem == [], "u does not divide f + hv + v^2"
            u = R.monic(u2)
            v = R.mod(R.add(self.h, v), u)
        return (R.monic(u), R.mod(v, u))

    def add(self, D1, D2):
        R = self.R
        u1, v1 = D1
        u2, v2 = D2
        d1, e1, e2 = R.xgcd(u1, u2)
        d, c1, s3 = R.xgcd(d1, R.add(R.add(v1, v2), self.h))
        s1, s2 = R.mul(c1, e1), R.mul(c1, e2)
        dd = R.mul(d, d)
        u, rem = R.divmod(R.mul(u1, u2), dd)
        assert rem == []
        t = R.add(R.add(R.mul(R.mul(s1, u1), v2), R.mul(R.mul(s2, u2), v1)),
                  R.mul(s3, R.add(R.mul(v1, v2), self.f)))
        v, rem = R.divmod(t, d)
        assert rem == []
        v = R.mod(v, u)
        return self.reduce(u, v)

    def mul(self, k, D):
        acc = self.zero
        for bit in bin(k)[2:]:
            acc = self.add(acc, acc)
            if bit == "1":
                acc = self.add(acc, D)
        return acc


def curve_of(name):
    c = CURVES[name]
    F = Field(c["k"])
    f = coeffs(c["f"], c["k"])
    h = coeffs(c["h"], c["k"])
    lead = f[-1]
    if lead != 1:
        # X = c x, Y = c^g y: F_i = f_i c^(2g - i) (top 1), H_i = h_i c^(g - i).
        f = [F.mul(a, F.pow(lead, 2 * G - i)) for i, a in enumerate(f[:-1])] + [1]
        h = [F.mul(a, F.pow(lead, G - i)) for i, a in enumerate(h)]
    return F, Jacobian(F, f, h, G), c["r"]


def divisor(js):
    m = js["mumford"]
    return (trim([int(x) for x in m["u"]]), trim([int(x) for x in m["v"]]))


def check(name, path):
    F, J, r = curve_of(name)
    rep = json.load(open(path))
    out = {"report": os.path.basename(path), "curve": name}
    out["curve_h_matches"] = [int(x) for x in rep["shape"]["h"]] == J.h
    d1 = divisor(rep["instance"]["d1"])
    d2 = divisor(rep["instance"]["d2"])
    out["d1_valid"], out["d2_valid"] = J.valid(d1), J.valid(d2)
    out["d1_nonzero"] = d1 != J.zero
    ok = out["d1_valid"] and out["d2_valid"]
    # Group arithmetic only on valid divisors; an invalid one fails the rest.
    out["r_d1_zero"] = ok and J.mul(r, d1) == J.zero
    out["r_d2_zero"] = ok and J.mul(r, d2) == J.zero
    k = int(rep["index_calculus"]["recovered"])
    out["k"] = str(k)
    out["k_d1_equals_d2"] = ok and J.mul(k, d1) == d2
    planted = rep["instance"].get("planted_k")
    out["matches_planted"] = None if planted is None else int(planted) == k
    ch = rep["instance"].get("challenge")
    if ch:
        digest = hashlib.sha256(("ic.hec.challenge/v1\n" + ch["label"]).encode()).hexdigest()
        out["challenge_label"] = ch["label"]
        out["challenge_seed_matches"] = digest == ch["seed_sha256"]
    flags = [v for key, v in out.items() if key not in ("report", "curve", "k", "challenge_label")]
    out["pass"] = all(v is not False for v in flags)
    return out


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    results = [check(sys.argv[1], p) for p in sys.argv[2:]]
    print(json.dumps(results, indent=1))
    sys.exit(0 if all(r["pass"] for r in results) else 1)
