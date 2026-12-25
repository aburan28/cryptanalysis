#!/usr/bin/env python3
"""Frozen full-prime-order and split-line base selector; no candidate probes."""
from __future__ import annotations

import hashlib
import json
import resource
import subprocess
import sys
from array import array
from datetime import datetime, timezone
from pathlib import Path

FIELDS = (10007, 40009, 160001, 640007)
OUT = Path(__file__).with_name("selection.json")
DOMAIN = b"prime-m6-split-line-pencil-v1"
fd_cache: dict[int, dict] = {}


def fdb(n: int) -> dict:
    if n not in fd_cache:
        raw = subprocess.run(
            ["curl", "-fsS", "--max-time", "20", f"https://factordb.com/api?query={n}"],
            check=True, capture_output=True, text=True,
        ).stdout
        row = json.loads(raw)
        fd_cache[n] = {
            "n": n, "fid": row["id"], "status": row["status"],
            "factors": row["factors"],
            "fetched_utc": datetime.now(timezone.utc).isoformat(),
        }
    return fd_cache[n]


def squares(p: int) -> array:
    roots = array("i", [-1]) * p
    for y in range(p):
        v = y * y % p
        if roots[v] < 0:
            roots[v] = y
    return roots


def group_order(p: int, h: list[int], b: int, roots: array) -> int:
    summation = 0
    for hx in h:
        v = (hx + b) % p
        summation += 0 if v == 0 else (1 if roots[v] >= 0 else -1)
    return p + 1 + summation


def ec_add(p: int, a: int, P, Q):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        den = 2 * y1 % p
        num = (3 * x1 * x1 + a) % p
    else:
        den = (x2 - x1) % p
        num = (y2 - y1) % p
    if den == 0:
        raise AssertionError("non-invertible chord")
    lam = num * pow(den, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def hash_point(p: int, a: int, b: int, roots: array, role: str,
               idx: int, forbidden: set[tuple[int, int]]):
    rejected = 0
    for nonce in range(10 * p):
        digest = hashlib.sha256(
            DOMAIN + b"|" + role.encode() + b"|" +
            f"{p}|{a}|{b}|{idx}|{nonce}".encode()
        ).digest()
        x = int.from_bytes(digest[:16], "big") % p
        rhs = (x * x * x + a * x + b) % p
        y = roots[rhs]
        if y < 0:
            rejected += 1
            continue
        if digest[16] & 1:
            y = (-y) % p
        P = (x, y)
        if P in forbidden:
            rejected += 1
            continue
        return P, nonce, rejected
    raise RuntimeError("coordinate stream exhausted")


def choose(p: int) -> dict:
    assert fdb(p)["status"] == "P", f"field {p} not proven prime in FactorDB"
    roots = squares(p)
    trail = []
    chosen = None
    for a in range(1, 17):
        h = [(x * x * x + a * x) % p for x in range(p)]
        for b in range(1, 257):
            if (4 * a * a * a + 27 * b * b) % p == 0:
                trail.append({"a": a, "b": b, "reason": "singular"})
                continue
            order = group_order(p, h, b, roots)
            record = fdb(order)
            trail.append({"a": a, "b": b, "r": order,
                          "fid": record["fid"], "status": record["status"],
                          "fetched_utc": record["fetched_utc"]})
            if record["status"] == "P" and order not in (p, p + 1):
                chosen = (a, b, order)
                break
        if chosen:
            break
    if chosen is None:
        return {"p": p, "blocked": "no eligible full prime order", "trail": trail}
    a, b, r = chosen
    # The full quadratic and cubic root tables are executed cold work.
    one = array("i", [-1]) * p
    two = array("i", [-1]) * p
    three = array("i", [-1]) * p
    count = array("b", [0]) * p
    for x in range(p):
        v = (x * x * x + a * x + b) % p
        slot = count[v]
        if slot == 0:
            one[v] = x
        elif slot == 1:
            two[v] = x
        elif slot == 2:
            three[v] = x
        else:
            raise AssertionError("cubic has >3 distinct roots")
        count[v] += 1
    k = 1
    while (3 * k) ** 6 < r:
        k += 1
    n = 3 * k
    fibers, line_trail, base = [], [], []
    for c in range(p):
        v = c * c % p
        t = count[v]
        if t != 3:
            line_trail.append({"c": c, "roots": t, "reason": "not_three_distinct"})
            continue
        pts = [(one[v], c), (two[v], c), (three[v], c)]
        assert len(set(pts)) == 3
        assert ec_add(p, a, ec_add(p, a, pts[0], pts[1]), pts[2]) is None
        fibers.append({"c": c, "points": pts, "root_count": t})
        base.extend(pts)
        if len(fibers) == k:
            break
    if len(fibers) != k:
        return {"p": p, "a": a, "b": b, "r": r,
                "blocked": "not enough split fibers", "trail": trail,
                "line_trail": line_trail}
    assert len(base) == n and len(set(base)) == n
    random_base, random_draws = [], []
    forbidden = set()
    for i in range(n):
        P, nonce, rejected = hash_point(p, a, b, roots, "random-base", i, forbidden)
        forbidden.add(P)
        random_base.append(P)
        random_draws.append({"index": i, "nonce": nonce, "rejected": rejected})
    G, g_nonce, g_reject = hash_point(p, a, b, roots, "generator", 0, set())
    Qs, qdraws = [], []
    forbidden = set(base) | set(random_base) | {G}
    for i in range(4):
        Q, nonce, rejected = hash_point(p, a, b, roots, "target", i, forbidden)
        forbidden.add(Q)
        Qs.append(Q)
        qdraws.append({"index": i, "nonce": nonce, "rejected": rejected})
    return {
        "p": p, "a": a, "b": b, "r": r, "K": k, "N": n,
        "group_order_fdb": fdb(r), "field_fdb": fdb(p),
        "curve_selection_trail": trail, "line_rejection_trail": line_trail,
        "fibers": fibers, "structured_base": base,
        "random_base": random_base, "random_draws": random_draws,
        "G": G, "G_nonce": g_nonce, "G_rejected": g_reject,
        "targets": Qs, "target_draws": qdraws,
        "source_domain": DOMAIN.decode(),
        "root_table_entries": p,
        "root_table_fp_ops": {"M": 2 * p, "S": 2 * p, "A": 2 * p,
                              "I": 0},
        "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (
            1024 if sys.platform.startswith("linux") else 1
        ),
    }


def main():
    result = {"schema": "split-line-selection/v1", "frozen_protocol": "PROTOCOL.md",
              "selection": [choose(p) for p in FIELDS]}
    OUT.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps([{"p": x["p"], "a": x.get("a"), "b": x.get("b"),
                       "r": x.get("r"), "K": x.get("K"),
                       "curve_candidates": len(x.get("curve_selection_trail", x.get("trail", []))),
                       "line_rejects": len(x.get("line_rejection_trail", [])),
                       "blocked": x.get("blocked")} for x in result["selection"]]))


if __name__ == "__main__":
    main()
