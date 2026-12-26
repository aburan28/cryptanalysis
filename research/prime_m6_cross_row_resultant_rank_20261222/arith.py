#!/usr/bin/env python3
"""Count unavoidable row-resultant roots and exact natural six-sum yield."""
import hashlib
import itertools
import json
import math
import resource
from pathlib import Path

HERE = Path(__file__).resolve().parent
PANEL = json.loads((HERE / "INPUTS.json").read_text())["panel"]


class Field:
    def __init__(self, p):
        self.p = p
        self.m = self.s = self.a = self.i = self.leg = self.sqrt = self.ga = 0

    def add(self, x, y):
        self.a += 1
        return (x + y) % self.p

    def sub(self, x, y):
        self.a += 1
        return (x - y) % self.p

    def mul(self, x, y):
        self.m += 1
        return x * y % self.p

    def sqr(self, x):
        self.s += 1
        return x * x % self.p

    def pow(self, x, e):
        z = 1
        while e:
            if e & 1:
                z = self.mul(z, x)
            e >>= 1
            if e:
                x = self.sqr(x)
        return z

    def inv(self, x):
        assert x % self.p
        self.i += 1
        return self.pow(x, self.p - 2)

    def row(self):
        return dict(m=self.m, s=self.s, a=self.a, i=self.i, ga=self.ga,
                    leg=self.leg, sqrt=self.sqrt, fp=self.m + self.s + self.a)


def at_x(p, a, b, x, f):
    v = f.add(f.add(f.mul(f.sqr(x), x), f.mul(a, x)), b)
    if v == 0:
        return (x, 0)
    f.leg += 1
    if f.pow(v, (p - 1) // 2) != 1:
        return None
    f.sqrt += 1
    y = f.pow(v, (p + 1) // 4)
    assert f.sqr(y) == v
    if y & 1:
        y = f.sub(p, y)
    return (x, y)


def neg(point, f):
    return None if point is None else (point[0], f.sub(0, point[1]))


def add(left, right, a, f):
    f.ga += 1
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u:
        if f.add(y, v) == 0:
            return None
        slope = f.mul(f.add(f.mul(3, f.sqr(x)), a),
                      f.inv(f.mul(2, y)))
    else:
        slope = f.mul(f.sub(v, y), f.inv(f.sub(u, x)))
    X = f.sub(f.sub(f.sqr(slope), x), u)
    return (X, f.sub(f.mul(slope, f.sub(x, X)), y))


def scalar(k, point, a, f):
    out = None
    while k:
        if k & 1:
            out = add(out, point, a, f)
        k >>= 1
        if k:
            point = add(point, point, a, f)
    return out


def digest_points(points):
    encoded = json.dumps(sorted([list(point) for point in points]),
                         separators=(",", ":")).encode()
    return hashlib.sha256(encoded).hexdigest()


def controls():
    f = Field(5)
    point = (0, 0)
    assert add(None, point, 1, f) == point
    assert add(point, None, 1, f) == point
    assert add(point, point, 1, f) is None
    return f.row()

