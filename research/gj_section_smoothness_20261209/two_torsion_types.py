#!/usr/bin/env python3
"""Curve dependence of the canonical-section smoothness: the 2-torsion floor.

For E: y^2 = x^3 + a x + b and t = x/y, the divisor of t is

    div(t) = O + (zeros of x) - (2-torsion),

where the 2-torsion points are the roots of x^3 + a x + b.  The canonical
representative is

    D = P - O + div(t * U_u),

so its support contains the 2-torsion closed points.  If x^3 + a x + b has an
irreducible factor of degree e, then every nonzero representative has a closed
point of degree e in its support, and is therefore not B-smooth for B < e.
This holds for every u and every P; only the zero divisor is exempt.

This script factors the 2-torsion cubic for many curves and reports the degree
patterns, to show how special the full-rational-2-torsion curve y^2=x^3-x is.
"""

import json
import sys
from itertools import product


def trim(a, q):
    a = [x % q for x in a]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def divmod_poly(a, b, q):
    a = trim(a, q)
    b = trim(b, q)
    inv = pow(b[-1], q - 2, q)
    quo = [0] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
        f = a[-1] * inv % q
        shift = len(a) - len(b)
        quo[shift] = f
        for i in range(len(b)):
            a[i + shift] = (a[i + shift] - f * b[i]) % q
        a = trim(a, q)
    return trim(quo, q), a


def eval_poly(a, x, q):
    r = 0
    for c in reversed(a):
        r = (r * x + c) % q
    return r


def factor_degrees(P, q):
    """Degrees of the monic irreducible factors of P (degree <= 3)."""
    P = trim(P, q)
    out = []
    for tau in range(q):
        if eval_poly(P, tau, q) != 0:
            continue
        g = [(-tau) % q, 1]
        mu = 0
        while True:
            quo, rem = divmod_poly(P, g, q)
            if not (len(rem) == 1 and rem[0] == 0):
                break
            P = quo
            mu += 1
        if mu:
            out.append(1)
    if len(P) > 1:
        out.append(len(P) - 1)
    return sorted(out)


def discriminant_ok(a, b, q):
    return (4 * pow(a, 3, q) + 27 * pow(b, 2, q)) % q != 0


def curve_table(q):
    counts = {}
    examples = {}
    for a, b in product(range(q), repeat=2):
        if not discriminant_ok(a, b, q):
            continue
        degs = tuple(factor_degrees([b, a, 0, 1], q))
        counts[degs] = counts.get(degs, 0) + 1
        examples.setdefault(degs, (a, b))
    return counts, examples


def run():
    out = {}
    for q in (5, 7, 11, 13):
        counts, examples = curve_table(q)
        out[str(q)] = {
            "patterns": {str(k): v for k, v in sorted(counts.items())},
            "examples": {str(k): v for k, v in sorted(examples.items())},
            "total": sum(counts.values()),
        }
    # named examples
    out["named"] = {
        "y2=x3-x over F5": factor_degrees([0, 4, 0, 1], 5),
        "y2=x3+x+1 over F5": factor_degrees([1, 1, 0, 1], 5),
        "y2=x3+2x+3 over F5": factor_degrees([3, 2, 0, 1], 5),
        "y2=x3+6 over F7": factor_degrees([6, 0, 0, 1], 7),
        "y2=x3+x+1 over F7": factor_degrees([1, 1, 0, 1], 7),
    }
    return out


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "two_torsion_results.json"
    res = run()
    with open(out, "w") as fh:
        json.dump(res, fh, indent=2, sort_keys=True)
        fh.write("\n")
    for q in ("5", "7", "11", "13"):
        print("q=%s patterns %s" % (q, res[q]["patterns"]))
    print("named")
    for k, v in res["named"].items():
        print("  %-24s %s" % (k, v))
