#!/usr/bin/env python3
"""Count unavoidable row-resultant roots and exact natural six-sum yield."""
import hashlib
import itertools
import json
import math
import resource
from pathlib import Path

HERE = Path(__file__).resolve().parent
PANEL = json.loads((HERE / "INPUTS.json").read_text())["panel"]


class Field:
    def __init__(self, p):
        self.p = p
        self.m = self.s = self.a = self.i = self.leg = self.sqrt = self.ga = 0

    def add(self, x, y):
        self.a += 1
        return (x + y) % self.p

    def sub(self, x, y):
        self.a += 1
        return (x - y) % self.p

    def mul(self, x, y):
        self.m += 1
        return x * y % self.p

    def sqr(self, x):
        self.s += 1
        return x * x % self.p

    def pow(self, x, e):
        z = 1
        while e:
            if e & 1:
                z = self.mul(z, x)
            e >>= 1
            if e:
                x = self.sqr(x)
        return z

    def inv(self, x):
        assert x % self.p
        self.i += 1
        return self.pow(x, self.p - 2)

    def row(self):
        return dict(m=self.m, s=self.s, a=self.a, i=self.i, ga=self.ga,
                    leg=self.leg, sqrt=self.sqrt, fp=self.m + self.s + self.a)


def at_x(p, a, b, x, f):
    v = f.add(f.add(f.mul(f.sqr(x), x), f.mul(a, x)), b)
    if v == 0:
        return (x, 0)
    f.leg += 1
    if f.pow(v, (p - 1) // 2) != 1:
        return None
    f.sqrt += 1
    y = f.pow(v, (p + 1) // 4)
    assert f.sqr(y) == v
    if y & 1:
        y = f.sub(p, y)
    return (x, y)


def neg(point, f):
    return None if point is None else (point[0], f.sub(0, point[1]))


def add(left, right, a, f):
    f.ga += 1
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u:
        if f.add(y, v) == 0:
            return None
        slope = f.mul(f.add(f.mul(3, f.sqr(x)), a),
                      f.inv(f.mul(2, y)))
    else:
        slope = f.mul(f.sub(v, y), f.inv(f.sub(u, x)))
    X = f.sub(f.sub(f.sqr(slope), x), u)
    return (X, f.sub(f.mul(slope, f.sub(x, X)), y))


def scalar(k, point, a, f):
    out = None
    while k:
        if k & 1:
            out = add(out, point, a, f)
        k >>= 1
        if k:
            point = add(point, point, a, f)
    return out


def digest_points(points):
    encoded = json.dumps(sorted([list(point) for point in points]),
                         separators=(",", ":")).encode()
    return hashlib.sha256(encoded).hexdigest()


def controls():
    f = Field(5)
    point = (0, 0)
    assert add(None, point, 1, f) == point
    assert add(point, None, 1, f) == point
    assert add(point, point, 1, f) is None
    return f.row()


def run(p, a, b, r, n):
    scan = Field(p)
    points, rejected = [], 0
    for x in range(p // 3):
        if len(points) == n + 1:
            break
        point = at_x(p, a, b, x, scan)
        if point is None:
            rejected += 1
        else:
            points.append(point)
    assert len(points) == n + 1
    generator, base = points[0], points[1:]
    assert len(set(base)) == n
    order = Field(p)
    assert scalar(r, generator, a, order) is None
    fixed_scan = Field(p)
    fixed_q, fixed_rejected = None, 0
    for x in range(p // 2, p):
        fixed_q = at_x(p, a, b, x, fixed_scan)
        if fixed_q is not None:
            break
        fixed_rejected += 1
    assert fixed_q is not None and fixed_q not in base

    pair_ops = Field(p)
    pairs = {}
    pair_count = 0
    for i, j in itertools.combinations(range(n), 2):
        point = add(base[i], base[j], a, pair_ops)
        pairs.setdefault(point, []).append(((1 << i) | (1 << j), (i, j)))
        pair_count += 1
    M = len(pairs)
    assert M <= math.comb(n, 2)
    pair_x = {point[0] for point in pairs if point is not None}
    pair_zero = int(None in pairs)
    pair_sign_false = 2 * len(pair_x) - (M - pair_zero)
    assert pair_sign_false >= 0

    # Exhaustive eligible-source census is an audit, not attack work.
    audit = Field(p)
    excluded = {None, *base}
    support = set()
    excluded_subsets = 0
    for ids in itertools.combinations(range(n), 6):
        point = None
        for j in ids:
            point = add(point, base[j], a, audit)
        if point in excluded:
            excluded_subsets += 1
        else:
            support.add(point)
    eligible = r - 1 - n
    D6 = len(support)
    p_rel = D6 / eligible
    assert 0 < D6 <= math.comb(n, 6)

    # Directly enumerate every rational root of the row resultants. This is
    # a favorable output control, not a charged polynomial factorization.
    translate = Field(p)
    translated = []
    for c in pairs:
        z = add(fixed_q, neg(c, translate), a, translate)
        translated.append((z, neg(z, translate), c))
    finite_translated_x = {z[0] for z, _nz, _c in translated if z is not None}
    root_ops = Field(p)
    checks = Field(p)
    roots_per_row = []
    root_x_hits = 0
    full_point_hits = 0
    disjoint_witnesses = 0
    wrong_sign_hits = 0
    overlap_hits = 0
    exceptional_infinity = 0
    first_witness = None
    for row_point, row_entries in pairs.items():
        if row_point is None:
            continue
        row_roots = set()
        for z, negative_z, c in translated:
            if z is None:
                exceptional_infinity += 1
                continue
            plus = add(row_point, z, a, root_ops)
            minus = add(row_point, negative_z, a, root_ops)
            for candidate in (plus, minus):
                if candidate is None:
                    exceptional_infinity += 1
                else:
                    row_roots.add(candidate[0])
            if minus is None:
                continue
            needed = neg(minus, checks)  # z - row_point
            if needed[0] not in pair_x:
                continue
            if needed not in pairs:
                wrong_sign_hits += 1
                continue
            full_point_hits += 1
            valid = False
            for row_mask, row_ids in row_entries:
                for middle_mask, middle_ids in pairs[needed]:
                    for last_mask, last_ids in pairs[c]:
                        if (row_mask & middle_mask) or (row_mask & last_mask) or (middle_mask & last_mask):
                            continue
                        valid = True
                        disjoint_witnesses += 1
                        if first_witness is None:
                            first_witness = (row_ids, middle_ids, last_ids)
            if not valid:
                overlap_hits += 1
        roots_per_row.append(len(row_roots))
        root_x_hits += len(row_roots & pair_x)
    root_outputs = sum(roots_per_row)
    L_min = (M - 1) * math.ceil((M - 2) / 2)
    assert root_outputs >= L_min
    assert bool(disjoint_witnesses) == (fixed_q in support)
    verify = Field(p)
    verified = False
    if first_witness:
        ids = [j for pair in first_witness for j in pair]
        assert len(ids) == len(set(ids)) == 6
        total = None
        for j in ids:
            total = add(total, base[j], a, verify)
        verified = total == fixed_q
        assert verified
    optimistic = n * L_min / p_rel
    measured_proxy = n * (translate.row()["fp"] + root_ops.row()["fp"]) / p_rel
    out = dict(p=p, a=a, b=b, r=r, n=n, pair_subsets=pair_count,
               pair_distinct_full=M, pair_distinct_x=len(pair_x),
               pair_zero=pair_zero, pair_sign_false=pair_sign_false,
               six_subsets=math.comb(n, 6), six_excluded_subsets=excluded_subsets,
               six_support=D6, six_support_sha256=digest_points(support),
               eligible_sources=eligible, p_rel_num=D6, p_rel_den=eligible,
               p_rel=p_rel, fixed_q=fixed_q, fixed_q_hit=bool(disjoint_witnesses),
               fixed_q_disjoint_witnesses=disjoint_witnesses,
               fixed_q_verified=verified, translated_distinct_x=len(finite_translated_x),
               translated_zero=sum(z is None for z, _nz, _c in translated),
               rows=len(roots_per_row), root_outputs=root_outputs,
               row_roots_min=min(roots_per_row), row_roots_max=max(roots_per_row),
               formal_root_output_floor=L_min,
               root_x_hits=root_x_hits, full_point_hits=full_point_hits,
               wrong_sign_hits=wrong_sign_hits, overlap_hits=overlap_hits,
               exceptional_infinity=exceptional_infinity,
               optimistic_n_rows_root_ops=optimistic,
               optimistic_over_sqrt_r=optimistic / math.sqrt(r),
               direct_root_fp_n_rows_proxy=measured_proxy,
               direct_root_fp_over_sqrt_r=measured_proxy / math.sqrt(r),
               base_scan_ops=scan.row(), base_rejections=rejected,
               fixed_target_scan_ops=fixed_scan.row(), fixed_target_rejections=fixed_rejected,
               order_ops=order.row(), pair_ops=pair_ops.row(), translation_ops=translate.row(),
               direct_root_ops=root_ops.row(), candidate_check_ops=checks.row(),
               verification_ops=verify.row(), support_audit_ops_not_charged=audit.row(),
               exceptional_controls=controls(),
               peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    print(json.dumps(out, sort_keys=True))


def main():
    for panel in PANEL:
        run(*panel)


if __name__ == "__main__":
    main()
