#!/usr/bin/env python3
"""Frozen curve/base/coordinate-target selector; no candidate probe is run."""
from __future__ import annotations

from array import array
from datetime import datetime, timezone
from pathlib import Path
import hashlib
import json
import resource
import subprocess
import sys

FIELDS = (12011, 48017, 192007, 768013)
LENGTHS = (2, 3, 4, 5)
DOMAIN = b"prime-m6-progression-blocks-v1"
OUT = Path(__file__).with_name("selection.json")
FDBCACHE: dict[int, dict] = {}


def fdb(n: int) -> dict:
    if n not in FDBCACHE:
        raw = subprocess.check_output(
            ["curl", "-fsS", "--max-time", "20", f"https://factordb.com/api?query={n}"], text=True
        )
        item = json.loads(raw)
        FDBCACHE[n] = {"n": n, "fid": item["id"], "status": item["status"],
                       "factors": item.get("factors", []),
                       "fetched_utc": datetime.now(timezone.utc).isoformat()}
    return FDBCACHE[n]


def root_table(p: int) -> array:
    roots = array("i", [-1]) * p
    for y in range(p):
        v = y * y % p
        if roots[v] < 0:
            roots[v] = y
    return roots


def group_order(p: int, h: list[int], b: int, roots: array) -> int:
    z = 0
    for hx in h:
        v = (hx + b) % p
        z += 0 if v == 0 else (1 if roots[v] >= 0 else -1)
    return p + 1 + z


def add(p: int, a: int, P, Q):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x == u and (y + v) % p == 0:
        return None
    num, den = ((3 * x * x + a) % p, 2 * y % p) if P == Q else ((v - y) % p, (u - x) % p)
    lam = num * pow(den, -1, p) % p
    w = (lam * lam - x - u) % p
    return (w, (lam * (x - w) - y) % p)


def mul(p: int, a: int, k: int, P):
    R = None
    while k:
        if k & 1:
            R = add(p, a, R, P)
        P = add(p, a, P, P)
        k >>= 1
    return R


def digest(role: str, p: int, a: int, b: int, i: int, nonce: int) -> bytes:
    return hashlib.sha256(DOMAIN + b"|" + role.encode() + b"|" +
                          f"{p}|{a}|{b}|{i}|{nonce}".encode()).digest()


def scalar(role: str, p: int, a: int, b: int, r: int, i: int, nonce: int) -> int:
    return 1 + int.from_bytes(digest(role, p, a, b, i, nonce), "big") % (r - 1)


def point(role: str, p: int, a: int, b: int, roots: array, i: int, forbidden: set):
    rejects = 0
    for nonce in range(10 * p):
        d = digest(role, p, a, b, i, nonce)
        x = int.from_bytes(d[:16], "big") % p
        y = roots[(x * x * x + a * x + b) % p]
        if y < 0:
            rejects += 1
            continue
        if d[16] & 1:
            y = (-y) % p
        P = (x, y)
        if P in forbidden:
            rejects += 1
            continue
        return P, nonce, rejects
    raise RuntimeError("coordinate stream exhausted")


def choose(p: int, L: int) -> dict:
    assert fdb(p)["status"] == "P", f"field {p} not proven prime in FactorDB"
    roots = root_table(p)
    trail: list[dict] = []
    picked = None
    for a in range(1, 17):
        h = [(x * x * x + a * x) % p for x in range(p)]
        for b in range(1, 257):
            if (4 * a * a * a + 27 * b * b) % p == 0:
                trail.append({"a": a, "b": b, "reason": "singular"})
                continue
            r = group_order(p, h, b, roots)
            row = fdb(r)
            trail.append({"a": a, "b": b, "r": r, "fid": row["fid"],
                          "status": row["status"], "fetched_utc": row["fetched_utc"]})
            if row["status"] == "P" and r not in (p, p + 1):
                picked = (a, b, r)
                break
        if picked:
            break
    if picked is None:
        return {"p": p, "L": L, "blocked": "no eligible full prime order", "curve_trail": trail}
    a, b, r = picked
    G, g_nonce, g_reject = point("generator", p, a, b, roots, 0, set())
    assert mul(p, a, r, G) is None
    used: set[int] = set()
    blocks, block_draws = [], []
    for j in range(3):
        for nonce in range(10 * r):
            start = scalar("block", p, a, b, r, j, nonce)
            ss = [(start + t) % r for t in range(L)]
            if 0 in ss or any(s in used for s in ss):
                continue
            used.update(ss)
            blocks.append(ss)
            block_draws.append({"index": j, "nonce": nonce, "rejected": nonce, "start": start})
            break
        else:
            raise RuntimeError("block stream exhausted")
    random_scalars, random_draws = [], []
    random_used: set[int] = set()
    for i in range(3 * L):
        for nonce in range(10 * r):
            s = scalar("paired", p, a, b, r, i, nonce)
            if s in random_used:
                continue
            random_used.add(s)
            random_scalars.append(s)
            random_draws.append({"index": i, "nonce": nonce, "rejected": nonce})
            break
        else:
            raise RuntimeError("paired stream exhausted")
    structured = [mul(p, a, s, G) for block in blocks for s in block]
    paired = [mul(p, a, s, G) for s in random_scalars]
    forbidden = set(structured) | set(paired) | {G}
    targets, target_draws = [], []
    for i in range(4):
        Q, nonce, rejected = point("target", p, a, b, roots, i, forbidden)
        forbidden.add(Q)
        targets.append(Q)
        target_draws.append({"index": i, "nonce": nonce, "rejected": rejected})
    masks = [[scalar("mask", p, a, b, r, i, j) - 1 for j in range(256)] for i in range(4)]
    return {"p": p, "a": a, "b": b, "r": r, "L": L, "N": 3 * L,
            "field_fdb": fdb(p), "order_fdb": fdb(r), "curve_trail": trail,
            "G": G, "G_nonce": g_nonce, "G_rejected": g_reject,
            "block_scalars": blocks, "block_draws": block_draws,
            "structured_base": structured, "paired_scalars": random_scalars,
            "paired_base": paired, "paired_draws": random_draws,
            "targets": targets, "target_draws": target_draws, "masks": masks,
            "root_table_entries_fixture": p,
            "selection_peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss *
                (1024 if sys.platform.startswith("linux") else 1)}


def main():
    result = {"schema": "progression-block-selection/v1", "protocol": "PROTOCOL.md",
              "domain": DOMAIN.decode(), "selection": [choose(p, L) for p, L in zip(FIELDS, LENGTHS)]}
    OUT.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps([{"p": x["p"], "a": x.get("a"), "b": x.get("b"),
                       "r": x.get("r"), "L": x["L"], "candidate_count": len(x["curve_trail"]),
                       "blocked": x.get("blocked")} for x in result["selection"]]))


if __name__ == "__main__":
    main()
