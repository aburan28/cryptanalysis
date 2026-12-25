#!/usr/bin/env python3
"""Minimal counted full-point 3+3 cost/yield screen; no DLP solver."""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import resource
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
DOMAIN = b"prime-m6-split-line-pencil-v1"
FIELDS = {"dev": (10007, 40009, 160001), "holdout": (640007,)}


class Curve:
    def __init__(self, p: int, a: int, b: int):
        self.p, self.a, self.b = p, a, b
        self.ops = Counter()

    def addf(self, x: int, y: int) -> int:
        self.ops["A"] += 1
        return (x + y) % self.p

    def subf(self, x: int, y: int) -> int:
        self.ops["A"] += 1
        return (x - y) % self.p

    def negf(self, x: int) -> int:
        self.ops["A"] += 1
        return (-x) % self.p

    def mulf(self, x: int, y: int) -> int:
        self.ops["M"] += 1
        return x * y % self.p

    def sqrf(self, x: int) -> int:
        self.ops["S"] += 1
        return x * x % self.p

    def invf(self, x: int) -> int:
        if x == 0:
            raise ZeroDivisionError("field inversion of zero")
        self.ops["I"] += 1
        return pow(x, -1, self.p)

    def neg(self, P):
        return None if P is None else (P[0], self.negf(P[1]))

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if self.addf(y1, y2) == 0:
                return None
            assert P == Q
            xx = self.sqrf(x1)
            num = self.addf(self.addf(xx, xx), self.addf(xx, self.a))
            den = self.addf(y1, y1)
        else:
            num = self.subf(y2, y1)
            den = self.subf(x2, x1)
        slope = self.mulf(num, self.invf(den))
        x3 = self.subf(self.subf(self.sqrf(slope), x1), x2)
        y3 = self.subf(self.mulf(slope, self.subf(x1, x3)), y1)
        return x3, y3

    def scalar(self, k: int, P):
        Q = None
        while k:
            if k & 1:
                Q = self.add(Q, P)
            k >>= 1
            if k:
                P = self.add(P, P)
        return Q

    def reset(self):
        self.ops.clear()

    def snapshot(self):
        return {name: self.ops[name] for name in ("M", "S", "A", "I")}


def point(P):
    return None if P is None else tuple(P)


def cost(ops: dict) -> int:
    return sum(ops.values())


def add_ops(*vectors: dict) -> dict:
    return {name: sum(v.get(name, 0) for v in vectors)
            for name in ("M", "S", "A", "I")}


def setup_cost(row: dict, arm: str, verifier: dict) -> dict:
    p = row["p"]
    common_draws = 1 + row["G_rejected"] + 4 + sum(
        x["rejected"] for x in row["target_draws"]
    )
    if arm == "structured":
        table = row["root_table_fp_ops"]
        line_tests = len(row["line_rejection_trail"]) + row["K"]
        return add_ops(table, {"S": line_tests},
                       {"M": 2 * common_draws, "S": common_draws,
                        "A": 2 * common_draws}, verifier)
    draws = row["N"] + sum(x["rejected"] for x in row["random_draws"])
    return add_ops({"S": p},
                   {"M": 2 * (common_draws + draws),
                    "S": common_draws + draws,
                    "A": 2 * (common_draws + draws)})


def triple_table(curve: Curve, base: list):
    pairs = {}
    for i in range(len(base)):
        for j in range(i, len(base)):
            pairs[i, j] = curve.add(base[i], base[j])
    table = {}
    tuples = 0
    for i in range(len(base)):
        for j in range(i, len(base)):
            for k in range(j, len(base)):
                key = curve.add(pairs[i, j], base[k])
                table.setdefault(key, (i, j, k))
                tuples += 1
    return table, tuples


def six_support(curve: Curve, base: list):
    all_keys = set()
    distinct_keys = set()
    total = 0
    for ids in itertools.combinations_with_replacement(range(len(base)), 6):
        acc = None
        for i in ids:
            acc = curve.add(acc, base[i])
        all_keys.add(acc)
        if len(set(ids)) == 6:
            distinct_keys.add(acc)
        total += 1
    return len(all_keys), len(distinct_keys), total, curve.snapshot()


def rank_mod(rows: list[list[int]], modulus: int) -> int:
    if not rows:
        return 0
    a = [[x % modulus for x in row] for row in rows]
    pivot_row = 0
    for col in range(len(a[0])):
        pivot = next((i for i in range(pivot_row, len(a)) if a[i][col]), None)
        if pivot is None:
            continue
        a[pivot_row], a[pivot] = a[pivot], a[pivot_row]
        inv = pow(a[pivot_row][col], -1, modulus)
        a[pivot_row] = [(x * inv) % modulus for x in a[pivot_row]]
        for i in range(len(a)):
            if i != pivot_row and a[i][col]:
                f = a[i][col]
                a[i] = [(x - f * y) % modulus for x, y in zip(a[i], a[pivot_row])]
        pivot_row += 1
        if pivot_row == len(a):
            break
    return pivot_row


def mask(row: dict, target: int, probe: int) -> int:
    payload = DOMAIN + b"|mask|" + (
        f"{row['p']}|{row['a']}|{row['b']}|{row['r']}|{target}|{probe}"
    ).encode()
    return int.from_bytes(hashlib.sha256(payload).digest(), "big") % row["r"]


def query(curve: Curve, table: dict, R):
    looked_up = 0
    for first, ids in table.items():
        other = curve.add(R, curve.neg(first))
        looked_up += 1
        if other not in table:
            continue
        row = tuple(sorted(ids + table[other]))
        return row, curve.snapshot(), looked_up
    return None, curve.snapshot(), looked_up


def screen_curve(row: dict):
    p, a, b, r, n = (row[k] for k in ("p", "a", "b", "r", "N"))
    bases = {"structured": [point(P) for P in row["structured_base"]],
             "random": [point(P) for P in row["random_base"]]}
    setup = {}
    for arm, base in bases.items():
        c = Curve(p, a, b)
        c.reset()
        verified = {}
        if arm == "structured":
            for fiber in row["fibers"]:
                pts = [point(P) for P in fiber["points"]]
                assert c.add(c.add(pts[0], pts[1]), pts[2]) is None
            verified = c.snapshot()
            c.reset()
        base_ops = setup_cost(row, arm, verified)
        table, triples = triple_table(c, base)
        table_ops = c.snapshot()
        c.reset()
        S, S_distinct, six_tuples, census_ops = six_support(c, base)
        assert S <= len(table) ** 2
        setup[arm] = {
            "base": base, "table": table, "T": len(table),
            "triple_tuples": triples, "triple_duplicates": triples - len(table),
            "S": S, "S_distinct": S_distinct, "six_tuples": six_tuples,
            "p_rel": S / r, "base_ops": base_ops, "table_ops": table_ops,
            "census_ops_diagnostic": census_ops,
        }
    G = point(row["G"])
    targets = [point(Q) for Q in row["targets"]]
    probes = []
    for qi, Q in enumerate(targets):
        for j in range(256):
            u = mask(row, qi, j)
            src_curve = Curve(p, a, b)
            R = src_curve.add(Q, src_curve.scalar(u, G))
            item = {"target": qi, "probe": j, "u": u, "R": R,
                    "source_ops": src_curve.snapshot(), "arms": {}}
            for arm, data in setup.items():
                c = Curve(p, a, b)
                ids, q_ops, looked_up = query(c, data["table"], R)
                if ids is not None:
                    c.reset()
                    acc = None
                    for idx in ids:
                        acc = c.add(acc, data["base"][idx])
                    assert acc == R
                    q_ops = add_ops(q_ops, c.snapshot())
                item["arms"][arm] = {"hit": ids is not None, "ids": ids,
                                     "query_ops": q_ops, "lookups": looked_up}
            probes.append(item)
    arms = {}
    for arm, data in setup.items():
        hits = [z for z in probes if z["arms"][arm]["hit"]]
        known = []
        if arm == "structured":
            for fiber in row["fibers"]:
                v = [0] * (n + 5)
                for P in fiber["points"]:
                    v[data["base"].index(point(P))] += 1
                known.append(v)
        rows = list(known)
        for z in hits:
            v = [0] * (n + 5)
            for idx in z["arms"][arm]["ids"]:
                v[idx] += 1
            v[n + z["target"]] -= 1
            v[n + 4] -= z["u"]
            rows.append(v)
        mean_source = sum(cost(z["source_ops"]) for z in probes) / len(probes)
        mean_query = sum(cost(z["arms"][arm]["query_ops"]) for z in probes) / len(probes)
        mean_lookups = sum(z["arms"][arm]["lookups"] for z in probes) / len(probes)
        base_total = cost(data["base_ops"]) + cost(data["table_ops"])
        p_rel = data["p_rel"]
        arms[arm] = {
            "N": n, "T": data["T"], "triple_tuples": data["triple_tuples"],
            "triple_duplicates": data["triple_duplicates"],
            "S": data["S"], "S_distinct": data["S_distinct"],
            "six_tuples": data["six_tuples"], "p_rel": p_rel,
            "base_ops": data["base_ops"], "table_ops": data["table_ops"],
            "census_ops_diagnostic": data["census_ops_diagnostic"],
            "hits": len(hits), "mean_source_ops": mean_source,
            "mean_query_ops": mean_query, "mean_lookups": mean_lookups,
            "optimistic_one_row_ops": base_total + (mean_source + mean_query) / p_rel,
            "optimistic_N_rows_ops": base_total + n * (mean_source + mean_query) / p_rel,
            "known_row_rank": rank_mod(known, r),
            "native_augmented_rank": rank_mod(rows, r),
            "columns": n + 5,
        }
    return {"p": p, "a": a, "b": b, "r": r, "N": n, "K": row["K"],
            "curve_selection_candidates": len(row["curve_selection_trail"]),
            "line_rejections": len(row["line_rejection_trail"]),
            "root_table_entries": row["root_table_entries"],
            "arms": arms, "probes": probes,
            "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (
                1024 if sys.platform.startswith("linux") else 1
            )}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--phase", choices=tuple(FIELDS), required=True)
    args = parser.parse_args()
    blob = (HERE / "selection.json").read_bytes()
    panel = json.loads(blob)
    rows = [x for x in panel["selection"] if x["p"] in FIELDS[args.phase]]
    assert len(rows) == len(FIELDS[args.phase]) and all("blocked" not in x for x in rows)
    output = {"schema": "split-line-screen/v1", "phase": args.phase,
              "selection_sha256": hashlib.sha256(blob).hexdigest(),
              "curves": [screen_curve(x) for x in rows]}
    path = HERE / f"candidate-{args.phase}.json"
    path.write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps([{"p": x["p"], "r": x["r"], "N": x["N"],
                       "structured": {k: x["arms"]["structured"][k]
                                      for k in ("T", "S", "hits", "known_row_rank")},
                       "random": {k: x["arms"]["random"][k]
                                  for k in ("T", "S", "hits")}}
                      for x in output["curves"]]))


if __name__ == "__main__":
    main()
