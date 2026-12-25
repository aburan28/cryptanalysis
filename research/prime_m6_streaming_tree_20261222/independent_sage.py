#!/usr/bin/env sage -python
"""Independent Sage group-law replay of the sampled collision-tree census."""
import hashlib
import itertools
import json
from pathlib import Path
from sage.all import EllipticCurve, GF

HERE = Path(__file__).resolve().parent
PANEL = [(4099, 3368, 1303, 4073, 20),
         (65519, 35217, 65113, 65831, 24),
         (131071, 35095, 108302, 131009, 28),
         (524287, 45093, 323012, 524497, 30)]


def curve_points(p, a, b, n):
    field = GF(p)
    curve = EllipticCurve(field, [a, b])
    found = []
    for x in range(p // 3):
        if len(found) == n + 1:
            break
        xx = field(x)
        rhs = xx**3 + field(a) * xx + field(b)
        if not rhs.is_square():
            continue
        yy = rhs.sqrt()
        y = int(yy)
        if y & 1:
            y = p - y
        found.append(curve(xx, field(y)))
    target = None
    for x in range(p // 2, p):
        xx = field(x)
        rhs = xx**3 + field(a) * xx + field(b)
        if rhs.is_square():
            yy = rhs.sqrt()
            y = int(yy)
            if y & 1:
                y = p - y
            target = curve(xx, field(y))
            break
    assert len(found) == n + 1 and target is not None
    return curve, found[0], found[1:], target


def priority(master, p, side, ids):
    data = (master + bytes([0]) + str(p).encode("ascii") + bytes([0]) +
            side.encode("ascii") + bytes([0]) +
            b"".join(i.to_bytes(2, "big") for i in ids))
    return hashlib.sha256(data).digest()


def choose(master, p, side, n, k):
    all_triples = list(itertools.combinations(range(n), 3))
    return sorted(sorted(all_triples,
                         key=lambda ids: (priority(master, p, side, ids), ids))[:k])


def coordinates(point):
    return None if point.is_zero() else (int(point[0]), int(point[1]))


def run(panel, master, expected):
    p, a, b, r, n = panel
    curve, generator, base, target = curve_points(p, a, b, n)
    assert int(curve.cardinality()) == r
    assert not curve.is_supersingular()
    assert r * generator == curve(0)
    assert coordinates(target) == tuple(expected["fixed_q"])
    k = expected["k"]
    assert k**3 <= r < (k + 1)**3
    left_ids = choose(master, p, "L", n, k)
    right_ids = choose(master, p, "R", n, k)
    left_digest = hashlib.sha256(json.dumps(left_ids).encode()).hexdigest()
    right_digest = hashlib.sha256(json.dumps(right_ids).encode()).hexdigest()
    assert left_digest == expected["left_triples_digest"]
    assert right_digest == expected["right_triples_digest"]
    left = [(base[i] + base[j] + base[m], {i, j, m}, (i, j, m))
            for i, j, m in left_ids]
    right = [(base[i] + base[j] + base[m], {i, j, m}, (i, j, m))
             for i, j, m in right_ids]
    excluded = {curve(0), *base}
    support = set()
    disjoint = zero = bad = 0
    for lp, li, _ in left:
        for rp, ri, _ in right:
            if li & ri:
                continue
            disjoint += 1
            q = lp + rp
            if q.is_zero():
                zero += 1
            if q in excluded:
                bad += 1
            else:
                support.add(q)
    x_support = {int(point[0]) for point in support}
    fixed_matches = sum(not (li & ri) and lp + rp == target
                        for lp, li, _ in left for rp, ri, _ in right)
    # The producer's collision-compressed counter can be smaller than this
    # raw pair count; exact source support and fixed hit are invariant.
    assert len(support) == expected["distinct_support"]
    assert len(x_support) == expected["distinct_x"]
    assert len(support) == expected["p_rel_num"]
    assert r - 1 - n == expected["p_rel_den"]
    assert (fixed_matches > 0) == expected["fixed_q_hit"]
    assert 2 * len(x_support) - len(support) == expected["sign_false_points"]
    out = dict(p=p, r=r, n=n, k=k, curve_order=int(curve.cardinality()),
               ordinary=True, left_digest=left_digest, right_digest=right_digest,
               exact_disjoint_raw_pairs=disjoint, exact_zero_raw_pairs=zero,
               exact_excluded_raw_pairs=bad, exact_support=len(support),
               exact_x_support=len(x_support), exact_p_rel_num=len(support),
               exact_p_rel_den=r - 1 - n, fixed_q_hit=bool(fixed_matches),
               fixed_q_raw_witnesses=fixed_matches)
    print(json.dumps(out, sort_keys=True))


def main():
    manifest = json.loads((HERE / "seed_manifest.json").read_text())
    master = bytes.fromhex(manifest["master_seed_hex"])
    rows = [json.loads(line) for line in (HERE / "results.jsonl").read_text().splitlines()]
    assert len(rows) == len(PANEL)
    for panel, row in zip(PANEL, rows):
        run(panel, master, row)


if __name__ == "__main__":
    main()
