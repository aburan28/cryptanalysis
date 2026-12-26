#!/usr/bin/env python3
"""Cold BSGS and 32-jump negation-aware rho on every frozen natural Q."""
from __future__ import annotations

import hashlib
import json
import math
import resource
import sys
from pathlib import Path

from probe_blocks import Curve, tup

HERE = Path(__file__).resolve().parent
DOMAIN = b"prime-m6-progression-blocks-controls-v1"


def h(parts: str, tally: dict) -> int:
    tally["sha256"] += 1
    return int.from_bytes(hashlib.sha256(DOMAIN + b"|" + parts.encode()).digest(), "big")


def rss_bytes() -> int:
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (
        1024 if sys.platform.startswith("linux") else 1
    )


def bsgs(row: dict, Q):
    p, a, b, r = (row[k] for k in ("p", "a", "b", "r"))
    G = tup(row["G"])
    c = Curve(p, a)
    m = math.isqrt(r) + 1
    babies = {}
    P = None
    for j in range(m):
        babies.setdefault(P, j)
        P = c.add(P, G)
    stride = c.neg(c.mul(m, G))
    giant = Q
    for i in range(m + 1):
        if giant in babies:
            k = (i * m + babies[giant]) % r
            if c.mul(k, G) == Q:
                return {"log": k, "giant_steps": i,
                        "baby_table_entries": len(babies),
                        "fp_ops": c.counts(),
                        "hash_lookups": m + i + 1,
                        "peak_rss_bytes": rss_bytes()}
        giant = c.add(giant, stride)
    raise RuntimeError(f"cold BSGS failed p={p}")


def rho32(row: dict, Q, target_index: int):
    p, a, b, r = (row[k] for k in ("p", "a", "b", "r"))
    G = tup(row["G"])
    c = Curve(p, a)
    tally = {"sha256": 0, "scalar_mod_ops": 0, "walk_calls": 0,
             "zero_denominators": 0, "failed_verifications": 0,
             "scalar_mod_inversions": 0}

    def canon(state):
        P, u, v = state
        if P is not None and P[1] > p // 2:
            tally["scalar_mod_ops"] += 2
            return c.neg(P), (-u) % r, (-v) % r
        return state

    for retry in range(1024):
        jumps = []
        for j in range(32):
            du = h(f"jump/a/{p}/{a}/{b}/{target_index}/{retry}/{j}", tally) % r
            dv = h(f"jump/b/{p}/{a}/{b}/{target_index}/{retry}/{j}", tally) % r
            J = c.add(c.mul(du, G), c.mul(dv, Q))
            jumps.append((J, du, dv))

        def step(state):
            P, u, v = state
            bucket = (h(f"partition/{p}/{a}/{b}/{P}", tally) % 32)
            J, du, dv = jumps[bucket]
            tally["scalar_mod_ops"] += 2
            tally["walk_calls"] += 1
            return canon((c.add(P, J), (u + du) % r, (v + dv) % r))

        u = h(f"start/a/{p}/{a}/{b}/{target_index}/{retry}", tally) % r
        v = h(f"start/b/{p}/{a}/{b}/{target_index}/{retry}", tally) % r
        start = canon((c.add(c.mul(u, G), c.mul(v, Q)), u, v))
        tortoise = step(start)
        hare = step(step(start))
        for _ in range(80 * math.isqrt(r) + 100):
            if tortoise[0] == hare[0]:
                tally["scalar_mod_ops"] += 2
                den = (tortoise[2] - hare[2]) % r
                if den:
                    tally["scalar_mod_inversions"] += 1
                    k = (hare[1] - tortoise[1]) * pow(den, -1, r) % r
                    tally["scalar_mod_ops"] += 2
                    if c.mul(k, G) == Q:
                        return {"log": k, "retry": retry,
                                "fp_ops": c.counts(), **tally,
                                "peak_rss_bytes": rss_bytes()}
                    tally["failed_verifications"] += 1
                else:
                    tally["zero_denominators"] += 1
                break
            tortoise = step(tortoise)
            hare = step(step(hare))
    raise RuntimeError(f"rho32 exhausted 1024 retries p={p} target={target_index}")


def main():
    assert (HERE / "candidate-dev.json").exists()
    assert (HERE / "candidate-holdout.json").exists()
    rows = json.loads((HERE / "selection.json").read_text())["selection"]
    out = []
    for row in rows:
        for target_index, target in enumerate(row["targets"]):
            Q = tup(target)
            exact = bsgs(row, Q)
            rho = rho32(row, Q, target_index)
            assert exact["log"] == rho["log"]
            out.append({"p": row["p"], "r": row["r"],
                        "target_index": target_index, "Q": Q,
                        "bsgs": exact, "rho32": rho})
            (HERE / "controls-progress.json").write_text(json.dumps(out, indent=2) + "\n")
            print(json.dumps({"p": row["p"], "target_index": target_index,
                              "log": exact["log"],
                              "bsgs_fp_ops": sum(exact["fp_ops"].values()),
                              "rho_fp_ops": sum(rho["fp_ops"].values()),
                              "rho_retry": rho["retry"]}), flush=True)
    (HERE / "controls.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
