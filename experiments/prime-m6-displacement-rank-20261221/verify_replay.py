#!/usr/bin/env python3
"""Independent Python replay of the diagonal and shift displacement ranks."""
from __future__ import annotations

import hashlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
PINNED = {
    "screen.rs": "d1bcd9aa3ff1e2696413eb2afb4f800b095a7a925ba5686278bcd05573a9e08c",
    "baseline-corrected.txt": "cfddff51102a0b109e80df1eb004c0199c38deb5d5698fb450e259d91d9d8b7f",
    "raw.txt": "61a1bbefd27a4140b3df46d7435255ec0bddbaa1a7a6a8d4b8de76d0c5e9b867",
}


def rows(path: Path) -> list[tuple[str, dict[str, str]]]:
    out = []
    for line in path.read_text().splitlines():
        kind, *fields = line.split()
        out.append((kind, dict(field.split("=", 1) for field in fields)))
    return out


def roots(x: int, p: int, a: int, b: int) -> tuple[int, int] | None:
    rhs = (x * x * x + a * x + b) % p
    if rhs == 0:
        return x, 0
    if pow(rhs, (p - 1) // 2, p) != 1:
        return None
    y = pow(rhs, (p + 1) // 4, p)
    assert y * y % p == rhs
    return x, min(y, p - y)


def base(p: int, a: int, b: int, start: int, size: int) -> list[tuple[int, int]]:
    points = []
    for offset in range(p):
        point = roots((start + offset) % p, p, a, b)
        if point is not None:
            points.append(point)
            if len(points) == size:
                return points
    raise AssertionError("incomplete base")


def add(left: tuple[int, int] | None, right: tuple[int, int] | None,
        p: int, a: int) -> tuple[int, int] | None:
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u and (y + v) % p == 0:
        return None
    if x == u:
        slope = (3 * x * x + a) * pow(2 * y, -1, p) % p
    else:
        slope = (v - y) * pow(u - x, -1, p) % p
    out_x = (slope * slope - x - u) % p
    return out_x, (slope * (x - out_x) - y) % p


def rank(matrix: list[list[int]], p: int) -> int:
    matrix = [row[:] for row in matrix]
    n = len(matrix)
    r = 0
    for col in range(n):
        pivot = next((i for i in range(r, n) if matrix[i][col]), None)
        if pivot is None:
            continue
        matrix[r], matrix[pivot] = matrix[pivot], matrix[r]
        inv = pow(matrix[r][col], -1, p)
        for i in range(r + 1, n):
            if not matrix[i][col]:
                continue
            factor = matrix[i][col] * inv % p
            for j in range(col + 1, n):
                matrix[i][j] = (matrix[i][j] - factor * matrix[r][j]) % p
            matrix[i][col] = 0
        r += 1
    return r


def replay_target(row: dict[str, str]) -> None:
    p, a, b, order = {
        2579: (2579, 983, 1748, 2621),
        33647: (33647, 24268, 14204, 33547),
        63211: (63211, 54713, 13500, 63647),
    }[int(row["p"])]
    n = int(row["B"])
    assert n**3 >= order and (n - 1) ** 3 < order
    start = 0 if row["arm"] == "window0" else p // 3
    fb = base(p, a, b, start, n)
    q = int(row["qx"]), int(row["qy"])
    assert (q[1] * q[1] - q[0] ** 3 - a * q[0] - b) % p == 0
    residual = [add(q, (x, -y % p), p, a) for x, y in fb]
    assert all(point is not None for point in residual)
    h = []
    for u, v in residual:
        hrow = []
        for x, y in fb:
            d = (u - x) ** 2 % p
            numerator = ((u + x) * (u * x + a) + 2 * b + 2 * v * y) % p
            product = 1
            for root_x, _ in fb:
                product = product * (numerator - root_x * d) % p
            hrow.append(product)
        h.append(hrow)
    c = [[(residual[i][0] - fb[j][0]) * h[i][j] % p for j in range(n)]
         for i in range(n)]
    t = [[(h[i][j] - h[i - 1][j - 1]) % p if i and j else h[i][j]
          for j in range(n)] for i in range(n)]
    assert rank(c, p) == int(row["rank_c"])
    assert rank(t, p) == int(row["rank_t"])


def main() -> None:
    for name, digest in PINNED.items():
        assert hashlib.sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    old = rows(HERE / "baseline-corrected.txt")
    new = rows(HERE / "raw.txt")
    assert len(old) == len(new) == 201
    targets = 0
    summaries = 0
    for (old_kind, old_row), (kind, row) in zip(old, new, strict=True):
        assert kind == old_kind
        assert {key: row[key] for key in old_row} == old_row
        if kind == "target":
            replay_target(row)
            b = int(row["B"])
            assert int(row["generator_c_words"]) == 2 * b * int(row["rank_c"])
            assert int(row["generator_t_words"]) == 2 * b * int(row["rank_t"])
            targets += 1
        elif kind == "summary":
            b, count = int(row["B"]), int(row["targets"])
            assert int(row["disp_build_ms"]) == count * b * b
            assert int(row["disp_build_a"]) == count * (b * b + (b - 1) ** 2)
            assert int(row["rank_c_min"]) == int(row["rank_c_max"]) == b
            assert int(row["rank_t_min"]) == int(row["rank_t_max"]) == b
            assert float(row["candidate_B_hits_proxy_ms"]) > float(row["direct_B_hits_proxy_ms"])
            assert int(row["max_generator_c_words"]) == int(row["max_generator_t_words"]) == 2*b*b
            summaries += 1
    assert (targets, summaries) == (192, 6)
    print("PASS: pinned source/raw, 201 old-row projections, 192 independent rank pairs, six cost rows")


if __name__ == "__main__":
    main()
