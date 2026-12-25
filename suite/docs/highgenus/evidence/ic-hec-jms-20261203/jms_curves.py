#!/usr/bin/env python3
"""The genus-31 curves C62, C93, C124 and C155 of Jacobson, Menezes and Stein,
"Solving elliptic curve discrete logarithm problems using Weil descent"
(J. Ramanujan Math. Soc. 16, 2001), Table 1, as `ca-ic hec` arguments.

    y^2 + h(u) y = f(u) over F_{2^k} = F_2[w]/(m(w)),  #Jac = 2 r,  r prime.

A field element is printed as the integer whose bit i is the coefficient of
w^i in the polynomial basis modulo the paper's m(w). For k = 2..5 that is
also the CLI's modulus (the trinomial t^k + t^a + 1 with the smallest a, and
w^5 + w^2 + 1 for k = 5), so the integers are passed through unchanged.

    python3 jms_curves.py                 JSON for all four curves
    python3 jms_curves.py C124            JSON for one
    python3 jms_curves.py --shell C124    FLD=.. F=.. H=.. ORD=.. R=..
"""
import json
import sys

MOD = {2: 0b111, 3: 0b1011, 4: 0b10011, 5: 0b100101}  # w^2+w+1, w^3+w+1, w^4+w+1, w^5+w^2+1


def wpow(i, k):
    x = 1
    for _ in range(i):
        x <<= 1
        if x >> k & 1:
            x ^= MOD[k]
    return x


# Terms (exponent of u, power of w, None for the coefficient 1), as in Table 1.
CURVES = {
    "C62": dict(k=2,
                f=[(63, None), (62, 2), (48, None), (0, 2)],
                h=[(31, None), (30, None), (28, 1), (24, None), (16, 2), (0, 2)],
                r=2305843007560748609),
    "C93": dict(k=3,
                f=[(63, 4), (62, 5), (60, 5), (56, 3), (48, 5), (32, 1), (0, 5)],
                h=[(31, 2), (30, 5), (28, None), (24, 6), (0, 6)],
                r=4951760157141611728579495009),
    "C124": dict(k=4,
                 f=[(63, 3), (60, 7), (56, 3), (48, 3), (0, None)],
                 h=[(31, 9), (30, 12), (28, 8), (24, 13), (16, 6), (0, 6)],
                 r=10633823966279326985483775888689817121),
    "C155": dict(k=5,
                 f=[(63, 4), (62, 6), (60, 15), (56, 26), (48, 25), (32, 7), (0, 13)],
                 h=[(31, 2), (30, 7), (28, 30), (24, 22), (16, 3), (0, 22)],
                 r=22835963083295358096932727763065266972881541089),
}


def coeffs(terms, k):
    deg = max(e for e, _ in terms)
    c = [0] * (deg + 1)
    for e, w in terms:
        c[e] ^= 1 if w is None else wpow(w, k)
    return c


def args(name):
    c = CURVES[name]
    k = c["k"]
    return {
        "field": f"2^{k}",
        "f": ",".join(map(str, coeffs(c["f"], k))),
        "h": ",".join(map(str, coeffs(c["h"], k))),
        "order": str(2 * c["r"]),
        "r": str(c["r"]),
        "r_bits": c["r"].bit_length(),
    }


def shell(name):
    a = args(name)
    return f"FLD={a['field']} F={a['f']} H={a['h']} ORD={a['order']} R={a['r']}"


if __name__ == "__main__":
    argv = sys.argv[1:]
    if argv[:1] == ["--shell"]:
        print(shell(argv[1]))
    else:
        print(json.dumps({n: args(n) for n in (argv or CURVES)}, indent=1))
