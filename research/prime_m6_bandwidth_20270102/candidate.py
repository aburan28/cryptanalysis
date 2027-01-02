#!/usr/bin/env python3
"""Frozen explicit six-sum window table and charged source lookup microbenchmark."""
import hashlib
import itertools
import json
import math
from pathlib import Path

from arith import Curve, field_ops

HERE = Path(__file__).resolve().parent
SEEDS = json.loads((HERE / "SEEDS.json").read_text())
raw = (HERE / "input-candidate.json").read_bytes()
assert hashlib.sha256(raw).hexdigest() == SEEDS["source_candidate_sha256"]
SOURCE = json.loads(raw)


def delta(C, before):
    return {k: C.c[k] - before[k] for k in C.c}


def select(C, B):
    points = []
    rejected = 0
    for x in range(C.p // 2):
        P = C.point_at_x(x)
        if P is None:
            rejected += 1
        else:
            points.append(P)
        if len(points) == B + 1:
            break
    assert len(points) == B + 1
    G, base = points[0], points[1:]
    Q = next(P for x in range(C.p // 2, C.p) if (P := C.point_at_x(x)) is not None and P not in base)
    return G, base, Q, rejected


def run(row, w):
    p, a, b, r, B = row["p"], row["a"], row["b"], row["r"], row["N"]
    C = Curve(p, a, b)
    G, base, Q, rejected = select(C, B)
    assert list(G) == row["G"] and list(Q) == row["Q"]
    selection = C.c.copy()
    table = {}
    enumerated = 0
    collisions = 0
    for lo in range(B - 5):
        for hi in range(lo + 5, min(B, lo + w)):
            for middle in itertools.combinations(range(lo + 1, hi), 4):
                ids = (lo, *middle, hi)
                R = None
                for j in ids:
                    R = C.point_add(R, base[j])
                enumerated += 1
                if R in table:
                    collisions += 1
                else:
                    table[R] = ids
    expected = sum((B - k) * math.comb(k - 1, 4) for k in range(5, w))
    assert enumerated == expected
    table_ops = delta(C, selection)
    eligible = set(table) - {None, *base}
    support = len(eligible)
    p_rel = support / (r - B - 1)
    source_hits = 0
    verification_ops = []
    for t in row["trials"]:
        R = tuple(t["R"])
        ids = table.get(R)
        if ids is not None:
            before = C.c.copy()
            check = None
            for j in ids:
                check = C.point_add(check, base[j])
            assert check == R and max(ids) - min(ids) < w
            verification_ops.append(field_ops(delta(C, before)))
            source_hits += 1
    projected_trials = (B + 1) / p_rel if p_rel else None
    mean_source = row["mean_source_fp"]
    setup_fp = field_ops(selection) + field_ops(table_ops)
    mean_lookup = sum(verification_ops) / len(row["trials"])
    projected_fp = setup_fp + projected_trials * (mean_source + mean_lookup) if p_rel else None
    rho_fp = field_ops(row["phase_fp"]["rho"])
    return dict(p=p, r=r, B=B, w=w, G=G, Q=Q, rejected_x=rejected,
                subsets=enumerated, expected_subsets=expected, support_all=len(table),
                support_eligible=support, collisions=collisions, p_rel=p_rel,
                selection_counts=selection, table_counts=table_ops,
                setup_fp=setup_fp, source_trials=len(row["trials"]),
                source_hits=source_hits, source_failures=len(row["trials"])-source_hits,
                source_fp=row["source_fp"], mean_source_fp=mean_source,
                verification_fp=sum(verification_ops), mean_lookup_fp=mean_lookup,
                projected_trials=projected_trials, projected_fp=projected_fp,
                sqrt_r=math.sqrt(r), rho_fp=rho_fp,
                rho_log=row["rho"]["log"], rho_verified=row["rho"]["verified"],
                peak_table_records=len(table), rank_status="not measured; optimistic free rank")


def main():
    results = []
    for row in SOURCE["rows"]:
        for w in SEEDS["widths"]:
            if w <= row["N"]:
                z = run(row, w)
                print(f"r={z['r']} B={z['B']} w={w} L={z['subsets']} support={z['support_eligible']} "
                      f"hits={z['source_hits']}/{z['source_trials']} projected={z['projected_fp']:.0f} "
                      f"rho={z['rho_fp']}", flush=True)
                results.append(z)
    (HERE / "candidate.json").write_text(json.dumps({"schema":"prime-m6-bandwidth/results-v1", "rows":results}, indent=2)+"\n")


if __name__ == "__main__":
    main()
