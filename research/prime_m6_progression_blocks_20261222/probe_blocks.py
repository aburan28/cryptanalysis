#!/usr/bin/env python3
"""Counted cold 3+3 lookup screen for frozen progression and random bases."""
from __future__ import annotations

from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path
import argparse
import hashlib
import json
import resource
import sys

HERE = Path(__file__).parent
FIELDS = {"dev": {12011, 48017, 192007}, "holdout": {768013}}


class Curve:
    def __init__(self, p: int, a: int):
        self.p, self.a, self.ops = p, a, Counter()

    def A(self, x, y):
        self.ops["A"] += 1
        return (x + y) % self.p

    def D(self, x, y):
        self.ops["A"] += 1
        return (x - y) % self.p

    def M(self, x, y):
        self.ops["M"] += 1
        return x * y % self.p

    def S(self, x):
        self.ops["S"] += 1
        return x * x % self.p

    def I(self, x):
        assert x
        self.ops["I"] += 1
        return pow(x, -1, self.p)

    def neg(self, P):
        return None if P is None else (P[0], self.D(0, P[1]))

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        x, y = P
        u, v = Q
        if x == u:
            if self.A(y, v) == 0:
                return None
            assert P == Q
            xx = self.S(x)
            num = self.A(self.A(xx, xx), self.A(xx, self.a))
            den = self.A(y, y)
        else:
            num = self.D(v, y)
            den = self.D(u, x)
        lam = self.M(num, self.I(den))
        w = self.D(self.D(self.S(lam), x), u)
        return (w, self.D(self.M(lam, self.D(x, w)), y))

    def mul(self, k, P):
        Q = None
        while k:
            if k & 1:
                Q = self.add(Q, P)
            k >>= 1
            if k:
                P = self.add(P, P)
        return Q

    def counts(self):
        return {k: self.ops[k] for k in ("M", "S", "A", "I")}


def tup(P):
    return None if P is None else tuple(P)


def total(v):
    return sum(v.values())


def addv(*vs):
    return {k: sum(v.get(k, 0) for v in vs) for k in ("M", "S", "A", "I")}


def setup(row, arm):
    p, a, r, G, L = row["p"], row["a"], row["r"], tup(row["G"]), row["L"]
    c = Curve(p, a)
    if arm == "blocks":
        base = []
        for scalars in row["block_scalars"]:
            P = c.mul(scalars[0], G)
            base.append(P)
            for _ in scalars[1:]:
                P = c.add(P, G)
                base.append(P)
        assert base == [tup(P) for P in row["structured_base"]]
    else:
        base = [c.mul(s, G) for s in row["paired_scalars"]]
        assert base == [tup(P) for P in row["paired_base"]]
    base_ops = c.counts()
    c = Curve(p, a)
    table = {}
    if arm == "blocks":
        starts = [block[0] for block in row["block_scalars"]]
        for ids in combinations_with_replacement(range(3), 3):
            s = sum(starts[i] for i in ids) % r
            P = c.mul(s, G)
            for t in range(3 * (L - 1) + 1):
                table.setdefault(P, (s + t) % r)
                P = c.add(P, G)
        tuple_count = len(list(combinations_with_replacement(range(row["N"]), 3)))
        six_support = set()
        for ids in combinations_with_replacement(range(3), 6):
            s = sum(starts[i] for i in ids)
            six_support.update((s + t) % r for t in range(6 * (L - 1) + 1))
    else:
        pairs = {}
        for i in range(row["N"]):
            for j in range(i, row["N"]):
                pairs[i, j] = c.add(base[i], base[j])
        tuple_count = 0
        for i in range(row["N"]):
            for j in range(i, row["N"]):
                for k in range(j, row["N"]):
                    P = c.add(pairs[i, j], base[k])
                    table.setdefault(P, (row["paired_scalars"][i] + row["paired_scalars"][j] + row["paired_scalars"][k]) % r)
                    tuple_count += 1
        six_support = {sum(row["paired_scalars"][i] for i in ids) % r
                       for ids in combinations_with_replacement(range(row["N"]), 6)}
    table_ops = c.counts()
    assert len(six_support) <= len(table) ** 2
    assert all(c.mul(s, G) == P for P, s in list(table.items())[:10])
    return {"table": table, "T": len(table), "S": len(six_support),
            "p_rel": len(six_support) / r, "tuple_count": tuple_count,
            "base_ops": base_ops, "table_ops": table_ops,
            "memory_table_entries": len(table)}


def query(row, table, Q, u, R):
    c = Curve(row["p"], row["a"])
    checks = 0
    for P, s in table.items():
        other = c.add(R, c.neg(P))
        checks += 1
        if other not in table:
            continue
        d = (s + table[other] - u) % row["r"]
        if c.mul(d, tup(row["G"])) != Q:
            raise AssertionError("wrong candidate scalar")
        return {"hit": True, "log": d, "first": s, "second": table[other],
                "lookups": checks, "ops": c.counts()}
    return {"hit": False, "log": None, "first": None, "second": None,
            "lookups": checks, "ops": c.counts()}


def screen(row):
    p, a, r, G = row["p"], row["a"], row["r"], tup(row["G"])
    arms = {arm: setup(row, arm) for arm in ("blocks", "paired")}
    probes = []
    for qi, Qraw in enumerate(row["targets"]):
        Q = tup(Qraw)
        for j, u in enumerate(row["masks"][qi]):
            c = Curve(p, a)
            R = c.add(Q, c.mul(u, G))
            source_ops = c.counts()
            answers = {arm: query(row, data["table"], Q, u, R)
                       for arm, data in arms.items()}
            probes.append({"target": qi, "probe": j, "u": u, "R": R,
                           "source_ops": source_ops, "arms": answers})
    summary = {}
    for arm, data in arms.items():
        hits = [z for z in probes if z["arms"][arm]["hit"]]
        mean_source = sum(total(z["source_ops"]) for z in probes) / len(probes)
        mean_query = sum(total(z["arms"][arm]["ops"]) for z in probes) / len(probes)
        mean_lookups = sum(z["arms"][arm]["lookups"] for z in probes) / len(probes)
        setup_ops = total(data["base_ops"]) + total(data["table_ops"])
        summary[arm] = {k: data[k] for k in ("T", "S", "p_rel", "tuple_count",
                    "base_ops", "table_ops", "memory_table_entries")}
        summary[arm].update({"hits": len(hits), "mean_source_fp_ops": mean_source,
                             "mean_query_fp_ops": mean_query,
                             "mean_lookups": mean_lookups,
                             "optimistic_one_hit_fp_ops": setup_ops + (mean_source + mean_query) / data["p_rel"],
                             "optimistic_N_hit_fp_ops": setup_ops + row["N"] * (mean_source + mean_query) / data["p_rel"],
                             "free_membership_source_floor": r / data["S"],
                             "root_recovery_ops": 0,
                             "known_base_log_rank": row["N"],
                             "native_Q_column_in_span": [any(z["target"] == qi for z in hits) for qi in range(4)]})
    return {"p": p, "a": a, "b": row["b"], "r": r, "L": row["L"], "N": row["N"],
            "arms": summary, "probes": probes,
            "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss *
                (1024 if sys.platform.startswith("linux") else 1)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--phase", required=True, choices=FIELDS)
    phase = parser.parse_args().phase
    blob = (HERE / "selection.json").read_bytes()
    rows = [x for x in json.loads(blob)["selection"] if x["p"] in FIELDS[phase]]
    assert len(rows) == len(FIELDS[phase]) and all("blocked" not in x for x in rows)
    result = {"schema": "progression-block-screen/v1", "phase": phase,
              "selection_sha256": hashlib.sha256(blob).hexdigest(),
              "curves": [screen(x) for x in rows]}
    out = HERE / f"candidate-{phase}.json"
    out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps([{"p": x["p"], "r": x["r"], "L": x["L"],
                       "blocks": {k: x["arms"]["blocks"][k] for k in ("T", "S", "hits")},
                       "paired": {k: x["arms"]["paired"][k] for k in ("T", "S", "hits")}}
                      for x in result["curves"]]))


if __name__ == "__main__":
    main()
