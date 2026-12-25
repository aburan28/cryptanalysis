#!/usr/bin/env python3
"""Independent affine group law and full support replay; imports no producer code."""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DOMAIN = b"prime-m6-split-line-pencil-v1"


def neg(P, p):
    return None if P is None else (P[0], -P[1] % p)


def add(P, Q, a, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x == u and (y + v) % p == 0:
        return None
    slope = ((3 * x * x + a) * pow(2 * y, -1, p)) % p if P == Q else (
        (v - y) * pow(u - x, -1, p)
    ) % p
    X = (slope * slope - x - u) % p
    return X, (slope * (x - X) - y) % p


def mul(k, P, a, p):
    R = None
    while k:
        if k & 1:
            R = add(R, P, a, p)
        P = add(P, P, a, p)
        k >>= 1
    return R


def sum_points(points, a, p):
    R = None
    for P in points:
        R = add(R, P, a, p)
    return R


def rank_mod(rows, r):
    if not rows:
        return 0
    matrix = [[v % r for v in row] for row in rows]
    pivot = 0
    for col in range(len(matrix[0])):
        i = next((j for j in range(pivot, len(matrix)) if matrix[j][col]), None)
        if i is None:
            continue
        matrix[pivot], matrix[i] = matrix[i], matrix[pivot]
        scale = pow(matrix[pivot][col], -1, r)
        matrix[pivot] = [v * scale % r for v in matrix[pivot]]
        for j in range(pivot + 1, len(matrix)):
            factor = matrix[j][col]
            matrix[j] = [(v - factor * w) % r
                         for v, w in zip(matrix[j], matrix[pivot])]
        pivot += 1
        if pivot == len(matrix):
            break
    return pivot


def mask(row, target_index, probe_index):
    msg = DOMAIN + b"|mask|" + (
        f"{row['p']}|{row['a']}|{row['b']}|{row['r']}|{target_index}|{probe_index}"
    ).encode()
    return int.from_bytes(hashlib.sha256(msg).digest(), "big") % row["r"]


def direct_support(base, a, p):
    triples = set()
    support = {}
    distinct = set()
    for ids in itertools.combinations_with_replacement(range(len(base)), 3):
        triples.add(sum_points((base[j] for j in ids), a, p))
    for ids in itertools.combinations_with_replacement(range(len(base)), 6):
        P = sum_points((base[j] for j in ids), a, p)
        support.setdefault(P, ids)
        if len(set(ids)) == 6:
            distinct.add(P)
    return triples, support, distinct


def verify_curve(row, candidate, controls):
    p, a, b, r, n = (row[k] for k in ("p", "a", "b", "r", "N"))
    assert (p, a, b, r, n) == tuple(candidate[k] for k in ("p", "a", "b", "r", "N"))
    square_roots = {}
    for y in range(p):
        square_roots.setdefault(y * y % p, []).append(y)
    curve_points = 1 + sum(len(square_roots.get((x**3 + a * x + b) % p, []))
                           for x in range(p))
    assert curve_points == r
    G = tuple(row["G"])
    targets = [tuple(Q) for Q in row["targets"]]
    assert mul(r, G, a, p) is None and G is not None
    bases = {"structured": [tuple(P) for P in row["structured_base"]],
             "random": [tuple(P) for P in row["random_base"]]}
    assert all(len(base) == len(set(base)) == n for base in bases.values())
    for fiber in row["fibers"]:
        c = fiber["c"]
        roots = [x for x in range(p) if (x**3 + a * x + b - c * c) % p == 0]
        assert len(roots) == 3
        points = {(x, c) for x in roots}
        assert points == {tuple(P) for P in fiber["points"]}
        assert sum_points(points, a, p) is None
    # The two line signs are distinct rational point fibers unless c=0.
    for fiber in row["fibers"]:
        c = fiber["c"]
        assert all((x, -c % p) != (x, c) for x, _ in fiber["points"])

    support = {}
    known_rows = {}
    for arm, base in bases.items():
        triples, sums, distinct = direct_support(base, a, p)
        recorded = candidate["arms"][arm]
        assert (len(triples), len(sums), len(distinct)) == (
            recorded["T"], recorded["S"], recorded["S_distinct"]
        )
        assert recorded["triple_tuples"] == len(tuple(
            itertools.combinations_with_replacement(range(n), 3)
        ))
        support[arm] = sums
        known = []
        if arm == "structured":
            for fiber in row["fibers"]:
                v = [0] * (n + 5)
                for P in fiber["points"]:
                    v[base.index(tuple(P))] += 1
                known.append(v)
        assert rank_mod(known, r) == recorded["known_row_rank"]
        known_rows[arm] = known

    probes = candidate["probes"]
    assert len(probes) == 1024
    assert sorted((q["target"], q["probe"]) for q in probes) == list(
        itertools.product(range(4), range(256))
    )
    rows = {arm: list(known_rows[arm]) for arm in bases}
    hits = {arm: 0 for arm in bases}
    wrong_rows_rejected = 0
    for q in probes:
        i, j = q["target"], q["probe"]
        u = mask(row, i, j)
        R = add(targets[i], mul(u, G, a, p), a, p)
        assert u == q["u"]
        assert R == (None if q["R"] is None else tuple(q["R"]))
        for arm, base in bases.items():
            truth = R in support[arm]
            seen = q["arms"][arm]
            assert truth == seen["hit"]
            assert 0 <= seen["lookups"] <= candidate["arms"][arm]["T"]
            if not truth:
                assert seen["ids"] is None
                continue
            hits[arm] += 1
            ids = seen["ids"]
            assert ids == sorted(ids) and len(ids) == 6
            assert all(0 <= v < n for v in ids)
            assert sum_points((base[v] for v in ids), a, p) == R
            wrong = list(ids)
            wrong[0] = (wrong[0] + 1) % n
            assert sum_points((base[v] for v in wrong), a, p) != R
            wrong_rows_rejected += 1
            v = [0] * (n + 5)
            for idx in ids:
                v[idx] += 1
            v[n + i] = -1
            v[n + 4] = -u
            rows[arm].append(v)
    for arm in bases:
        assert hits[arm] == candidate["arms"][arm]["hits"]
        assert rank_mod(rows[arm], r) == candidate["arms"][arm]["native_augmented_rank"]

    logs = []
    for tid in range(4):
        ctrl = next(x for x in controls if x["p"] == p and x["target_index"] == tid)
        assert tuple(ctrl["Q"]) == targets[tid]
        k = ctrl["bsgs"]["log"]
        assert k == ctrl["rho32"]["log"] and mul(k, G, a, p) == targets[tid]
        logs.append(k)
    return {"p": p, "r": r, "curve_points": curve_points,
            "split_fibers": len(row["fibers"]), "probes": len(probes),
            "triple_keys": {arm: candidate["arms"][arm]["T"] for arm in bases},
            "six_support": {arm: len(support[arm]) for arm in bases},
            "hits": hits, "known_rank": {arm: rank_mod(known_rows[arm], r)
                                          for arm in bases},
            "native_rank": {arm: rank_mod(rows[arm], r) for arm in bases},
            "columns": n + 5, "control_logs": logs,
            "wrong_rows_rejected": wrong_rows_rejected}


def main():
    selection = json.loads((HERE / "selection.json").read_text())["selection"]
    controls = json.loads((HERE / "controls.json").read_text())
    assert len(controls) == 16
    panels = [json.loads((HERE / f"candidate-{phase}.json").read_text())
              for phase in ("dev", "holdout")]
    candidates = {c["p"]: c for panel in panels for c in panel["curves"]}
    assert len(candidates) == 4
    results = []
    for row in selection:
        result = verify_curve(row, candidates[row["p"]], controls)
        results.append(result)
        print(json.dumps(result), flush=True)
    (HERE / "audit.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
