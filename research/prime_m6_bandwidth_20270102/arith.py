#!/usr/bin/env python3
"""Counted prime-field curve arithmetic and cold same-target rho control."""
import hashlib
import itertools
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
PANEL = json.loads((HERE / "SEEDS.json").read_text())


class Curve:
    def __init__(self, p, a, b):
        self.p, self.a, self.b = p, a, b
        self.c = dict(M=0, S=0, A=0, I=0, legendre=0, sqrt=0, point_add=0)

    def add(self, x, y):
        self.c["A"] += 1
        return (x + y) % self.p

    def sub(self, x, y):
        self.c["A"] += 1
        return (x - y) % self.p

    def mul(self, x, y):
        self.c["M"] += 1
        return x * y % self.p

    def sq(self, x):
        self.c["S"] += 1
        return x * x % self.p

    def power(self, x, e):
        z = 1
        while e:
            if e & 1:
                z = self.mul(z, x)
            e >>= 1
            if e:
                x = self.sq(x)
        return z

    def inv(self, x):
        assert x % self.p
        self.c["I"] += 1
        return self.power(x, self.p - 2)

    def point_add(self, P, Q):
        self.c["point_add"] += 1
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % self.p == 0:
                return None
            num = self.add(self.mul(3, self.sq(x1)), self.a)
            den = self.mul(2, y1)
        else:
            num = self.sub(y2, y1)
            den = self.sub(x2, x1)
        slope = self.mul(num, self.inv(den))
        x3 = self.sub(self.sub(self.sq(slope), x1), x2)
        y3 = self.sub(self.mul(slope, self.sub(x1, x3)), y1)
        return (x3, y3)

    def point_mul(self, n, P):
        R = None
        while n:
            if n & 1:
                R = self.point_add(R, P)
            n >>= 1
            if n:
                P = self.point_add(P, P)
        return R

    def point_at_x(self, x):
        rhs = self.add(self.add(self.mul(self.sq(x), x), self.mul(self.a, x)), self.b)
        self.c["legendre"] += 1
        if rhs and self.power(rhs, (self.p - 1) // 2) != 1:
            return None
        self.c["sqrt"] += 1
        y = self.power(rhs, (self.p + 1) // 4)
        assert self.sq(y) == rhs  # all frozen p are 3 mod 4
        return (x, y if y % 2 == 0 else self.sub(0, y))

def field_ops(c):
    return sum(c[k] for k in ("M", "S", "A"))


def rho(C, G, Q, r):
    domain = PANEL["rho_domain"]
    jumps = []
    for i in range(16):
        digest = hashlib.sha256(bytes.fromhex(PANEL["master_hex"]) + f"{domain}/{C.p}/{i}".encode()).digest()
        a = 1 + int.from_bytes(digest[:16], "big") % (r - 1)
        b = 1 + int.from_bytes(digest[16:], "big") % (r - 1)
        jumps.append((a, b, C.point_add(C.point_mul(a, G), C.point_mul(b, Q))))
    seen = {}
    steps = 0
    for restart in range(12):
        seed = hashlib.sha256(bytes.fromhex(PANEL["master_hex"]) + f"{domain}/start/{C.p}/{restart}".encode()).digest()
        a = int.from_bytes(seed[:16], "big") % r
        b = 1 + int.from_bytes(seed[16:], "big") % (r - 1)
        R = C.point_add(C.point_mul(a, G), C.point_mul(b, Q))
        for _ in range(max(1000, 30 * math.isqrt(r))):
            prior = seen.get(R)
            if prior is not None and prior != (a, b):
                a0, b0 = prior
                den = (b - b0) % r
                if den:
                    d = (a0 - a) * pow(den, -1, r) % r
                    if C.point_mul(d, G) == Q:
                        return dict(log=d, steps=steps, restarts=restart,
                                    peak_states=len(seen), verified=True)
            seen[R] = (a, b)
            idx = ((R[0] if R else 0) ^ ((R[1] if R else 0) << 1)) & 15
            da, db, J = jumps[idx]
            R = C.point_add(R, J)
            a = (a + da) % r
            b = (b + db) % r
            steps += 1
    raise RuntimeError("rho exhausted frozen restart budget")
