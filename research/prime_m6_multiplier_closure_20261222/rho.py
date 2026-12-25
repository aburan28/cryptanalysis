#!/usr/bin/env python3
"""Cold same-target negation-aware Pollard rho for frozen multiplier screen."""

import gzip
import hashlib
import json
import random
import resource
import sys
import time
from pathlib import Path

from harness import Field, add_point, fp_ops


def scalar_mul(F, a, scalar, P, branches):
    total = None
    while scalar:
        if scalar & 1:
            total = add_point(F, a, total, P, branches)
        scalar >>= 1
        if scalar:
            P = add_point(F, a, P, P, branches)
    return total


def canonical(F, P, a, b, r):
    if P is not None and P[1] % 2:
        return (P[0], F.sub(0, P[1])), (-a) % r, (-b) % r
    return P, a, b


def add_counts(total, counts):
    for key, value in counts.items():
        total[key] += value


def one_curve(row):
    p, a, r = row["p"], row["a"], row["r"]
    G, Q = tuple(row["G"]), tuple(row["Q"])
    seed = hashlib.sha256(f"prime-m6-multiplier/1/rho/{p}".encode()).hexdigest()
    rng = random.Random(int(seed, 16))
    F = Field(p)
    branches = {k: 0 for k in ("identity", "inverse", "doubling", "ordinary")}
    phases = {name: {key: 0 for key in F.counts} for name in ("setup", "walk", "verify")}
    started = time.perf_counter()
    steps = 0
    failed_collisions = 0
    restarts = 0
    max_seen = 0
    hash_calls = 0
    solution = None
    collision = None

    while steps < 30000 and solution is None:
        restarts += 1
        salt = rng.getrandbits(64).to_bytes(8, "big")
        table = []
        F.reset()
        for _ in range(32):
            da, db = rng.randrange(r), rng.randrange(r)
            if da == db == 0:
                da = 1
            point = add_point(F, a, scalar_mul(F, a, da, G, branches),
                              scalar_mul(F, a, db, Q, branches), branches)
            table.append((da, db, point))
        aa, bb = rng.randrange(r), rng.randrange(r)
        X = add_point(F, a, scalar_mul(F, a, aa, G, branches),
                      scalar_mul(F, a, bb, Q, branches), branches)
        X, aa, bb = canonical(F, X, aa, bb, r)
        add_counts(phases["setup"], F.counts)
        F.reset()
        seen = {}

        while steps < 30000:
            old = seen.get(X)
            if old is not None:
                a0, b0 = old
                denominator = (b0 - bb) % r
                if denominator == 0:
                    failed_collisions += 1
                    break
                d = ((aa - a0) * pow(denominator, -1, r)) % r
                add_counts(phases["walk"], F.counts)
                F.reset()
                check = scalar_mul(F, a, d, G, branches)
                add_counts(phases["verify"], F.counts)
                F.reset()
                if check != Q:
                    raise AssertionError("rho collision did not verify")
                solution = d
                collision = {"a_old": a0, "b_old": b0,
                             "a_new": aa, "b_new": bb,
                             "denominator_mod_r": denominator}
                break
            seen[X] = (aa, bb)
            max_seen = max(max_seen, len(seen))
            word = b"O" if X is None else X[0].to_bytes(8, "big") + X[1].to_bytes(8, "big")
            j = int.from_bytes(hashlib.blake2s(salt + word, digest_size=2).digest(), "big") & 31
            hash_calls += 1
            da, db, step_point = table[j]
            X = add_point(F, a, X, step_point, branches)
            aa, bb = (aa + da) % r, (bb + db) % r
            X, aa, bb = canonical(F, X, aa, bb, r)
            steps += 1
        if solution is None:
            add_counts(phases["walk"], F.counts)

    return {
        "p": p, "r": r, "G": G, "Q": Q, "seed_sha256": seed,
        "scalar": solution, "verified": solution is not None,
        "censored": solution is None, "steps": steps,
        "failed_collisions": failed_collisions, "restarts": restarts,
        "max_seen": max_seen, "phase_counts": phases,
        "partition_hash_calls": hash_calls,
        "total_fp_ops": sum(fp_ops(value) for value in phases.values()),
        "branch_counts": branches,
        "process_peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        * (1024 if sys.platform.startswith("linux") else 1),
        "wall_s": time.perf_counter() - started,
        "collision": collision,
    }


def main():
    folder = Path(__file__).parent
    packed = (folder / "candidate.json.gz").read_bytes()
    freeze = json.loads((folder / "candidate-freeze.json").read_text())
    assert hashlib.sha256(packed).hexdigest() == freeze["gzip_sha256"]
    raw = gzip.decompress(packed)
    assert hashlib.sha256(raw).hexdigest() == freeze["uncompressed_sha256"]
    candidate = json.loads(raw)
    rows = [one_curve(row) for row in candidate["rows"] if row["m"] == 1]
    out = {"schema": "prime-m6-multiplier-rho/1",
           "candidate_sha256": freeze["uncompressed_sha256"], "rows": rows}
    (folder / "rho.json").write_text(json.dumps(out, sort_keys=True, indent=2) + "\n")
    for row in rows:
        print(row["r"], row["verified"], row["steps"], row["total_fp_ops"])


if __name__ == "__main__":
    main()
