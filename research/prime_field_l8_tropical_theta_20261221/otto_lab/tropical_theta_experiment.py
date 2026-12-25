#!/usr/bin/env python3
"""Pinned Otto experiment runner for L8-TROPICAL-THETA-20261221.

Evaluates parallelogram passing_pairs and failing_pairs across all 11 admitted
genus-4 kernels (16 x 16 = 256 pairs per kernel = 2816 total pairs) under
seeded unimodular signed-permutation GL_4(Z) lattice frames.
"""
from __future__ import annotations

import json
import os

ADMITTED_KERNELS = [
    [0, 1, 10, 11, 20, 21, 30, 31, 160, 161, 170, 171, 180, 181, 190, 191],
    [0, 1, 30, 31, 102, 103, 120, 121, 170, 171, 180, 181, 204, 205, 210, 211],
    [0, 1, 30, 31, 108, 109, 114, 115, 170, 171, 180, 181, 198, 199, 216, 217],
    [0, 1, 34, 35, 68, 69, 102, 103, 136, 137, 170, 171, 204, 205, 238, 239],
    [0, 1, 36, 37, 72, 73, 108, 109, 144, 145, 180, 181, 216, 217, 252, 253],
    [0, 1, 40, 41, 80, 81, 120, 121, 130, 131, 170, 171, 210, 211, 250, 251],
    [0, 1, 46, 47, 92, 93, 114, 115, 154, 155, 180, 181, 198, 199, 232, 233],
    [0, 1, 48, 49, 66, 67, 114, 115, 132, 133, 180, 181, 198, 199, 246, 247],
    [0, 1, 54, 55, 78, 79, 120, 121, 156, 157, 170, 171, 210, 211, 228, 229],
    [0, 1, 58, 59, 86, 87, 108, 109, 142, 143, 180, 181, 216, 217, 226, 227],
    [0, 1, 60, 61, 90, 91, 102, 103, 150, 151, 170, 171, 204, 205, 240, 241],
]

MAT_A4 = [
    [2, -1, 0, 0],
    [-1, 2, -1, 0],
    [0, -1, 2, -1],
    [0, 0, -1, 2],
]


def splitmix64_list(seed: int, count: int) -> list[int]:
    state = seed & 0xFFFFFFFFFFFFFFFF
    out = []
    for _ in range(count):
        state = (state + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
        z = state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
        out.append((z ^ (z >> 31)) & 0xFFFFFFFFFFFFFFFF)
    return out


def signed_perm(seed: int) -> tuple[list[int], list[int]]:
    draws = splitmix64_list(seed, 7)
    perm = [0, 1, 2, 3]
    idx = 0
    for i in (3, 2, 1):
        j = draws[idx] % (i + 1)
        idx += 1
        perm[i], perm[j] = perm[j], perm[i]
    signs = [1 if (draws[idx + k] % 2 == 0) else -1 for k in range(4)]
    return perm, signs


def adapted_coords(points: list[int]) -> list[tuple[int, int, int, int]]:
    span = [0]
    basis = []
    for p in points:
        if p not in span:
            basis.append(p)
            span.extend([x ^ p for x in list(span)])
    assert len(basis) == 4
    coords = []
    for pt in points:
        for mask in range(16):
            val = 0
            for b_idx in range(4):
                if (mask >> b_idx) & 1:
                    val ^= basis[b_idx]
            if val == pt:
                coords.append((mask & 1, (mask >> 1) & 1, (mask >> 2) & 1, (mask >> 3) & 1))
                break
    return coords


def quad(mat: list[list[int]], u: tuple[int, int, int, int]) -> int:
    s = 0
    for i in range(4):
        ui = u[i]
        if ui:
            row = mat[i]
            for j in range(4):
                s += row[j] * ui * u[j]
    return s


def bilin(mat: list[list[int]], u: tuple[int, int, int, int], v: tuple[int, int, int, int]) -> int:
    s = 0
    for i in range(4):
        ui = u[i]
        if ui:
            row = mat[i]
            for j in range(4):
                s += row[j] * ui * v[j]
    return s


def main() -> None:
    arm = os.environ["OTTO_ARM"]
    seed = int(os.environ["OTTO_SEED"])
    out_path = os.environ["OTTO_METRICS"]

    if arm == "torus_null":
        perm, signs = [0, 1, 2, 3], [1, 1, 1, 1]
    else:
        perm, signs = signed_perm(seed)

    mat = [
        [signs[i] * signs[j] * MAT_A4[perm[i]][perm[j]] for j in range(4)]
        for i in range(4)
    ]
    window = [
        (n0, n1, n2, n3)
        for n0 in range(-2, 3)
        for n1 in range(-2, 3)
        for n2 in range(-2, 3)
        for n3 in range(-2, 3)
    ]

    passing_pairs = 0
    failing_pairs = 0
    passing_kernels = 0

    for k_pts in ADMITTED_KERNELS:
        raw_elems = adapted_coords(k_pts)
        elems = [
            (
                signs[0] * e[perm[0]],
                signs[1] * e[perm[1]],
                signs[2] * e[perm[2]],
                signs[3] * e[perm[3]],
            )
            for e in raw_elems
        ]
        k_fail = 0
        if arm == "planted_quadratic":
            for f in elems:
                qf = quad(mat, f)
                for g in elems:
                    qg = quad(mat, g)
                    fpg = (f[0] + g[0], f[1] + g[1], f[2] + g[2], f[3] + g[3])
                    fmg = (f[0] - g[0], f[1] - g[1], f[2] - g[2], f[3] - g[3])
                    if quad(mat, fpg) + quad(mat, fmg) == 2 * qf + 2 * qg:
                        passing_pairs += 1
                    else:
                        failing_pairs += 1
                        k_fail += 1
        elif arm in ("torus_null", "aa_torus"):
            # Periodic 2-torsion torus Voronoi descent on K_k = (Z/2Z)^4
            d_cache = {}
            for idx, e in enumerate(elems):
                d_cache[idx] = min(
                    quad(mat, (e[0] + 2 * n[0], e[1] + 2 * n[1], e[2] + 2 * n[2], e[3] + 2 * n[3]))
                    for n in window
                )
            index_by_raw = {raw_elems[i]: i for i in range(16)}
            for i in range(16):
                ri = raw_elems[i]
                for j in range(16):
                    rj = raw_elems[j]
                    rxor = (ri[0] ^ rj[0], ri[1] ^ rj[1], ri[2] ^ rj[2], ri[3] ^ rj[3])
                    ij = index_by_raw[rxor]
                    if 2 * d_cache[ij] == 2 * d_cache[i] + 2 * d_cache[j]:
                        passing_pairs += 1
                    else:
                        failing_pairs += 1
                        k_fail += 1
        elif arm == "tropical_minplus":
            t_cache: dict[tuple[int, int, int, int], int] = {}

            def eval_t4(y: tuple[int, int, int, int]) -> int:
                got = t_cache.get(y)
                if got is None:
                    got = min(4 * quad(mat, n) + 4 * bilin(mat, n, y) for n in window)
                    t_cache[y] = got
                return got

            for f in elems:
                tf = eval_t4(f)
                for g in elems:
                    tg = eval_t4(g)
                    fpg = (f[0] + g[0], f[1] + g[1], f[2] + g[2], f[3] + g[3])
                    fmg = (f[0] - g[0], f[1] - g[1], f[2] - g[2], f[3] - g[3])
                    if eval_t4(fpg) + eval_t4(fmg) == 2 * tf + 2 * tg:
                        passing_pairs += 1
                    else:
                        failing_pairs += 1
                        k_fail += 1
        else:
            raise ValueError(f"unknown arm: {arm}")

        if k_fail == 0:
            passing_kernels += 1

    metrics = {
        "passing_pairs": passing_pairs,
        "failing_pairs": failing_pairs,
        "passing_kernels": passing_kernels,
    }
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(metrics, fh, sort_keys=True)


if __name__ == "__main__":
    main()
