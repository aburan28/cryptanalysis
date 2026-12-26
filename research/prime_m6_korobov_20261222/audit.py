#!/usr/bin/env python3
"""Independent point-law replay of candidate support, source rows and rho logs."""

import gzip
import hashlib
import itertools
import json
from pathlib import Path


def add(p, a, P, Q):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x == u and (y + v) % p == 0:
        return None
    if x == u:
        slope = ((3 * x * x + a) * pow(2 * y, p - 2, p)) % p
    else:
        slope = ((v - y) * pow((u - x) % p, p - 2, p)) % p
    z = (slope * slope - x - u) % p
    return z, (slope * (x - z) - y) % p


def mul(p, a, k, P):
    out = None
    while k:
        if k & 1:
            out = add(p, a, out, P)
        k >>= 1
        if k:
            P = add(p, a, P, P)
    return out


def point_at(p, a, b, x):
    v = (x * x * x + a * x + b) % p
    if v == 0:
        return x, 0
    if pow(v, (p - 1) // 2, p) != 1:
        return None
    y = pow(v, (p + 1) // 4, p)
    assert y * y % p == v
    return x, y if y % 2 == 0 else p - y


def order(p, a, b):
    total = 1
    for x in range(p):
        v = (x * x * x + a * x + b) % p
        total += 1 if v == 0 else 2 if pow(v, (p - 1) // 2, p) == 1 else 0
    return total


def digest(support):
    h = hashlib.sha256()
    for P in sorted(support, key=lambda v: (-1, -1) if v is None else v):
        h.update(("O" if P is None else f"{P[0]},{P[1]}").encode() + b"\n")
    return h.hexdigest()


def main():
    folder = Path(__file__).parent
    packed = (folder / "candidate.json.gz").read_bytes()
    freeze = json.loads((folder / "candidate-freeze.json").read_text())
    assert hashlib.sha256(packed).hexdigest() == freeze["gzip_sha256"]
    raw = gzip.decompress(packed)
    assert hashlib.sha256(raw).hexdigest() == freeze["uncompressed_sha256"]
    candidate = json.loads(raw)
    rho1 = json.loads((folder / "rho.json").read_text())
    rho2 = json.loads((folder / "rho-v2.json").read_text())
    assert len(candidate["rows"]) == len(rho1["rows"]) == len(rho2["rows"]) == 4
    audited = []
    for row, control1, control2 in zip(candidate["rows"], rho1["rows"], rho2["rows"]):
        p, a, b, r, n = (row[k] for k in ("p", "a", "b", "r", "N"))
        assert (4 * a**3 + 27 * b**2) % p
        assert order(p, a, b) == r and (p + 1 - r) % p != 0
        G, Q = tuple(row["G"]), tuple(row["Q"])
        base = [tuple(P) for P in row["factor_base"]]
        first = [P for x in range(p) if (P := point_at(p, a, b, x)) is not None][:n + 1]
        assert first == [G] + base
        assert Q == next(P for x in range(p - 1, -1, -1)
                         if (P := point_at(p, a, b, x)) is not None
                         and P != G and P != (G[0], (-G[1]) % p) and P not in base)
        support = {}
        for mask in itertools.combinations(range(n), 6):
            total = None
            for j in mask:
                total = add(p, a, total, base[j])
            support.setdefault(total, mask)
        assert len(support) == row["support_size"]
        assert digest(support) == row["support_sha256"]
        H = add(p, a, G, add(p, a, Q, Q))
        assert H == (tuple(row["H"]) if row["H"] is not None else None)
        assert H is not None
        hits = []
        point = None
        for i in range(1, 1025):
            point = add(p, a, point, H)
            assert point == add(p, a, mul(p, a, i, G), mul(p, a, 2 * i % r, Q))
            if point in support:
                hits.append({"i": i, "a": i % r, "b": 2 * i % r,
                             "mask": list(support[point])})
        assert hits == row["walk_hits_first_1024"]
        for control in (control1, control2):
            assert control["p"] == p and control["r"] == r
            d = control["scalar"]
            assert control["verified"] and not control["censored"]
            assert mul(p, a, d, G) == Q
            c = control["collision"]
            assert (c["a_old"] + c["b_old"] * d - c["a_new"] - c["b_new"] * d) % r == 0
            assert c["denominator_mod_r"] == (c["b_old"] - c["b_new"]) % r
        d = control1["scalar"]
        assert d == control2["scalar"] and (1 + 2 * d) % r != 0
        trap_z = -pow(d, -1, r) % r
        assert add(p, a, G, mul(p, a, trap_z, Q)) is None
        audited.append({"p": p, "r": r, "ordinary_trace": p + 1 - r,
                        "support_size": len(support), "walk_hits": len(hits),
                        "rho_scalar": d, "trap_z_after_reveal": trap_z,
                        "support_sha256": row["support_sha256"]})
    (folder / "audit.json").write_text(json.dumps({"schema": "prime-m6-korobov-audit/1",
                                               "rows": audited}, sort_keys=True, indent=2) + "\n")
    print("Independent candidate, rho and trap replay passed on", len(audited), "rungs")


if __name__ == "__main__":
    main()
