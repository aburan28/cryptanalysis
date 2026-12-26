#!/usr/bin/env python3
"""Independent direct-combination replay of the fixed-six support panel."""

import hashlib
import itertools
import json
from pathlib import Path


def add(p, a, left, right):
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u and (y + v) % p == 0:
        return None
    if x == u:
        slope = ((3 * x * x + a) * pow(2 * y, p - 2, p)) % p
    else:
        slope = ((v - y) * pow((u - x) % p, p - 2, p)) % p
    z = (slope * slope - x - u) % p
    return z, (slope * (x - z) - y) % p


def curve_order(p, a, b):
    total = 1
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            total += 1
        elif pow(rhs, (p - 1) // 2, p) == 1:
            total += 2
    return total


def support_digest(support):
    digest = hashlib.sha256()
    for point in sorted(support, key=lambda q: (-1, -1) if q is None else q):
        digest.update(("O" if point is None else f"{point[0]},{point[1]}").encode() + b"\n")
    return digest.hexdigest()


def main():
    folder = Path(__file__).parent
    data = json.loads((folder / "results.json").read_text())
    audited = []
    for row in data["rows"]:
        p, a, b, r = (row[k] for k in ("p", "a", "b", "r"))
        assert curve_order(p, a, b) == r
        assert (p + 1 - r) % p != 0  # Ordinary, not anomalous.
        base = [tuple(point) for point in row["base_points"]]
        assert len(set(x for x, _ in base)) == len(base) == row["N"]
        for x, y in base:
            assert (y * y - x * x * x - a * x - b) % p == 0
            assert y % 2 == 0
            assert add(p, a, (x, y), (x, (-y) % p)) is None
        support = set()
        for subset in itertools.combinations(base, 6):
            total = None
            for point in subset:
                total = add(p, a, total, point)
            support.add(total)
        assert len(support) == row["support_size"]
        assert support_digest(support) == row["support_sha256"]
        audited.append({"p": p, "order": r, "ordinary_trace": p + 1 - r,
                        "six_sum_support": len(support), "support_sha256": row["support_sha256"]})
    (folder / "audit.json").write_text(json.dumps({"schema": "prime-m6-btn-leaf-audit/1", "rows": audited}, indent=2) + "\n")
    print("Independent direct support and curve-order replay passed on", len(audited), "rungs")


if __name__ == "__main__":
    main()
