#!/usr/bin/env python3
"""Frozen x-bucket versus random-thinning six-summand component screen."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from dataclasses import dataclass


@dataclass(frozen=True)
class Point:
    x: int
    y: int


class Field:
    def __init__(self, p: int):
        self.p = p
        self.n = dict(M=0, S=0, A=0, I=0, leg=0, sqrt=0)

    def add(self, x: int, y: int) -> int:
        self.n["A"] += 1
        return (x + y) % self.p

    def sub(self, x: int, y: int) -> int:
        self.n["A"] += 1
        return (x - y) % self.p

    def mul(self, x: int, y: int) -> int:
        self.n["M"] += 1
        return x * y % self.p

    def sq(self, x: int) -> int:
        self.n["S"] += 1
        return x * x % self.p

    def pow(self, x: int, e: int) -> int:
        v = 1
        while e:
            if e & 1:
                v = self.mul(v, x)
            e >>= 1
            if e:
                x = self.sq(x)
        return v

    def inv(self, x: int) -> int:
        assert x % self.p
        self.n["I"] += 1
        return self.pow(x, self.p - 2)

    def snapshot(self) -> dict:
        return self.n.copy()


class Curve:
    def __init__(self, p: int, a: int, b: int, f: Field):
        self.p, self.a, self.b, self.f = p, a, b, f
        self.branches = dict(infinity=0, double=0, inverse=0, ordinary=0)

    def rhs(self, x: int) -> int:
        f = self.f
        return f.add(f.add(f.mul(f.sq(x), x), f.mul(self.a, x)), self.b)

    def roots(self, x: int) -> list[Point]:
        f = self.f
        z = self.rhs(x)
        if z == 0:
            return [Point(x, 0)]
        f.n["leg"] += 1
        if f.pow(z, (self.p - 1) // 2) != 1:
            return []
        assert self.p % 4 == 3
        f.n["sqrt"] += 1
        y = f.pow(z, (self.p + 1) // 4)
        assert f.sq(y) == z
        return [Point(x, y), Point(x, f.sub(0, y))]

    def neg(self, q: Point | None) -> Point | None:
        return None if q is None else Point(q.x, self.f.sub(0, q.y))

    def add(self, q: Point | None, s: Point | None) -> Point | None:
        if q is None or s is None:
            self.branches["infinity"] += 1
            return s if q is None else q
        f = self.f
        if q.x == s.x and f.add(q.y, s.y) == 0:
            self.branches["inverse"] += 1
            return None
        if q.x == s.x:
            self.branches["double"] += 1
            numerator = f.add(f.mul(3, f.sq(q.x)), self.a)
            denominator = f.mul(2, q.y)
        else:
            self.branches["ordinary"] += 1
            numerator = f.sub(s.y, q.y)
            denominator = f.sub(s.x, q.x)
        lam = f.mul(numerator, f.inv(denominator))
        x = f.sub(f.sub(f.sq(lam), q.x), s.x)
        y = f.sub(f.mul(lam, f.sub(q.x, x)), q.y)
        return Point(x, y)


def pick(curve: Curve, start: int, size: int, avoid_x: set[int] | None = None) -> list[Point]:
    out = []
    for x in range(start, curve.p):
        roots = curve.roots(x)
        if roots and (avoid_x is None or x not in avoid_x):
            out.append(min(roots, key=lambda q: q.y))
            if len(out) == size:
                return out
    raise AssertionError("coordinate scan exhausted")


def diff(a: dict, b: dict) -> dict:
    return {k: b[k] - a[k] for k in a}


def combine(*rows: dict) -> dict:
    return {k: sum(row[k] for row in rows) for k in rows[0]}


def ms(row: dict) -> int:
    return row["M"] + row["S"]


def mul_point(curve: Curve, p: Point, n: int) -> Point | None:
    acc = None
    base = p
    while n:
        if n & 1:
            acc = curve.add(acc, base)
        n >>= 1
        if n:
            base = curve.add(base, base)
    return acc


def count_points(p: int, a: int, b: int) -> int:
    total = 1
    for x in range(p):
        z = (x*x*x + a*x + b) % p
        total += 1 if z == 0 else (2 if pow(z, (p-1)//2, p) == 1 else 0)
    return total


def on_curve(p: Point | None, prime: int, a: int, b: int) -> bool:
    return p is None or (p.y*p.y - p.x*p.x*p.x - a*p.x - b) % prime == 0


def point_key(p: Point | None):
    return None if p is None else [p.x, p.y]


def blind_scalar(study: str, p: int, r: int, target: int, blind: int, used: set[int]) -> tuple[int, int]:
    cap = (1 << 64) - ((1 << 64) % r)
    retry = 0
    while True:
        label = f"{study}|blind|{p}|{target}|{blind}|{retry}".encode("ascii")
        v = int.from_bytes(hashlib.sha256(label).digest()[:8], "big")
        if v < cap and v % r not in used:
            a = v % r
            used.add(a)
            return a, retry
        retry += 1


def pair_lists(curve: Curve, base: list[Point], width: int):
    out = []
    for slot in range(3):
        left = base[(2*slot)*width:(2*slot+1)*width]
        right = base[(2*slot+1)*width:(2*slot+2)*width]
        out.append([(curve.add(p, q), 2*slot*width+i, (2*slot+1)*width+j)
                    for i, p in enumerate(left) for j, q in enumerate(right)])
    return out


def retained_lists(study: str, prime: int, q: int, pairs: list[list[tuple]]):
    prefix = [[row for row in rows if row[0] is not None and row[0].x % q == 0]
              for rows in pairs]
    random_arm = []
    for slot, rows in enumerate(pairs):
        eligible = [row for row in rows if row[0] is not None]
        ranked = sorted(eligible,
                        key=lambda row: hashlib.sha256(
                            f"{study}|thin|{prime}|{slot}|{row[1]}|{row[2]}".encode("ascii")
                        ).digest())
        chosen = {(row[1], row[2]) for row in ranked[:len(prefix[slot])]}
        random_arm.append([row for row in rows if (row[1], row[2]) in chosen])
    return {"prefix": prefix, "random": random_arm}


def table(curve: Curve, lists: list[list[tuple]]) -> tuple[dict, int]:
    found = {}
    entries = 0
    for p, i, j in lists[0]:
        for q, k, l in lists[1]:
            s = curve.add(p, q)
            found.setdefault(s, []).append((i, j, k, l))
            entries += 1
    return found, entries


def unit_controls():
    f = Field(127)
    c = Curve(127, 2, 3, f)
    p = pick(c, 0, 1)[0]
    assert c.add(None, p) == p
    assert c.add(p, c.neg(p)) is None
    doubled = c.add(p, p)
    assert on_curve(doubled, 127, 2, 3)
    assert p != c.neg(p)
    torsion = next(Point(x, 0) for x in range(127) if c.rhs(x) == 0)
    assert c.add(torsion, torsion) is None
    assert len({(0, 1, 2, 3, 4, 5), (0, 1, 2, 3, 4, 5)}) == 1
    return {"curve_order": count_points(127, 2, 3), "torsion": point_key(torsion),
            "branches": c.branches}


def run_cell(spec: dict, study: str, seed_hash: str, controls: dict):
    p, a, b, r, width, q = (spec[k] for k in
        ("p", "a", "b", "r", "list_length", "prefix_modulus"))
    f = Field(p)
    curve = Curve(p, a, b, f)
    assert count_points(p, a, b) == r
    assert a and b and r != p
    before = f.snapshot()
    base = pick(curve, 0, 6*width)
    base_cost = diff(before, f.snapshot())
    assert len({z.x for z in base}) == 6*width
    assert all(on_curve(z, p, a, b) for z in base)
    before = f.snapshot()
    first_target = pick(curve, (2*p+2)//3, 1)[0]
    target_cost = diff(before, f.snapshot())
    before = f.snapshot()
    targets = pick(curve, (2*p+2)//3, 32)
    diagnostic_target_cost = diff(before, f.snapshot())
    assert targets[0] == first_target
    assert not ({z.x for z in targets} & {z.x for z in base})
    before = f.snapshot()
    pairs = pair_lists(curve, base, width)
    pair_cost = diff(before, f.snapshot())
    arms = retained_lists(study, p, q, pairs)
    assert [len(z) for z in arms["prefix"]] == [len(z) for z in arms["random"]]
    assert all(arms["prefix"][slot] for slot in range(3))
    input_hash = hashlib.sha256()
    blinds = []
    retries = 0
    before = f.snapshot()
    for ti, target in enumerate(targets):
        used = set()
        one = []
        for bi in range(64):
            alpha, rejected = blind_scalar(study, p, r, ti, bi, used)
            retries += rejected
            shifted = curve.add(target, mul_point(curve, base[0], alpha))
            assert on_curve(shifted, p, a, b)
            input_hash.update(json.dumps([ti, bi, point_key(target), alpha, point_key(shifted)],
                                         separators=(",", ":")).encode("ascii"))
            one.append((alpha, shifted))
        blinds.append(one)
    blind_cost = diff(before, f.snapshot())
    result_arms = {}
    for arm_name, lists in arms.items():
        before = f.snapshot()
        sums4, entries = table(curve, lists)
        table_cost = diff(before, f.snapshot())
        digest = hashlib.sha256()
        probes = hits = successful_probes = 0
        seen_rows = set()
        probe_cost = {k: 0 for k in f.n}
        verify_cost = {k: 0 for k in f.n}
        for ti, one in enumerate(blinds):
            for bi, (alpha, shifted) in enumerate(one):
                for third, u, v in lists[2]:
                    before = f.snapshot()
                    need = curve.add(shifted, curve.neg(third))
                    probe_cost = combine(probe_cost, diff(before, f.snapshot()))
                    matches = sums4.get(need, [])
                    probes += 1
                    if matches:
                        successful_probes += 1
                    digest.update(json.dumps([ti, bi, u, v, point_key(need), len(matches)],
                                             separators=(",", ":")).encode("ascii"))
                    for i, j, k, l in matches:
                        before = f.snapshot()
                        check = None
                        for index in (i, j, k, l, u, v):
                            check = curve.add(check, base[index])
                        assert check == shifted
                        verify_cost = combine(verify_cost, diff(before, f.snapshot()))
                        row = (ti, alpha, i, j, k, l, u, v)
                        assert row not in seen_rows
                        seen_rows.add(row)
                        hits += 1
        unique = len(sums4)
        p_rel = unique / r
        nrelations = 6*width + 1
        setup = combine(base_cost, target_cost, pair_cost, table_cost)
        query_ms = ms(probe_cost)/probes + ms(blind_cost)/(32*64*len(lists[2]))
        cold_proxy = ms(setup) + nrelations/p_rel*query_ms + nrelations*ms(verify_cost)/max(1,hits)
        result_arms[arm_name] = {
            "retained_lengths": [len(z) for z in lists], "four_sum_entries": entries,
            "four_sum_unique": unique, "exact_p_rel": p_rel,
            "probes": probes, "successful_probes": successful_probes, "verified_hits": hits,
            "distinct_canonical_rows": len(seen_rows), "transcript_sha256": digest.hexdigest(),
            "dictionary_counts": table_cost, "probe_counts": probe_cost,
            "verification_counts": verify_cost, "setup_counts": setup,
            "per_probe_M_plus_S": ms(probe_cost)/probes,
            "optimistic_cold_B_row_M_plus_S": cold_proxy,
            "stored_point_bytes_lower_bound": 16*(3*width*width+entries),
            "hash_lookups": probes, "hash_insertions": entries,
        }
    return {"p": p, "a": a, "b": b, "r": r, "B": width, "q": q,
            "study": study, "seed_sha256": seed_hash, "unit_controls": controls,
            "base_counts": base_cost, "pair_counts": pair_cost, "target_one_counts": target_cost,
            "diagnostic_target_counts": diagnostic_target_cost, "blind_counts": blind_cost,
            "blind_retries": retries, "input_sha256": input_hash.hexdigest(),
            "curve_branches": curve.branches, "arms": result_arms}


def main():
    path = Path(__file__).with_name("SEEDS.json")
    raw = path.read_bytes()
    manifest = json.loads(raw)
    digest = hashlib.sha256(raw).hexdigest()
    assert digest == "e8595cd29bf0892b281f7bc1f5137307c09896f85ebd03024d5baf3f8df7d155"
    controls = unit_controls()
    assert controls["curve_order"] == 106
    for cell in manifest["cells"]:
        print(json.dumps(run_cell(cell, manifest["study_id"], digest, controls), sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
