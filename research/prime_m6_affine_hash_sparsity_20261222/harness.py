#!/usr/bin/env python3
"""Frozen affine S3 cost/yield screen; no discrete-log solver."""
import itertools
import json
import math
import resource
from pathlib import Path

from arith import Field, add as ec_add, at_x, neg

HERE = Path(__file__).resolve().parent
INPUTS = json.loads((HERE / "INPUTS.json").read_text())
ZERO = (0, 0, 0)


def select(p, a, b, n):
    f = Field(p)
    found = []
    rejected = 0
    for x in range(p // 3):
        if len(found) == n + 1:
            break
        pt = at_x(p, a, b, x, f)
        if pt is None:
            rejected += 1
        else:
            found.append(pt)
    assert len(found) == n + 1
    qf = Field(p)
    for x in range(p // 2, p):
        q = at_x(p, a, b, x, qf)
        if q is not None:
            break
    assert q not in found
    return found[0], found[1:], q, f, qf, rejected


def poly_const(x, p):
    x %= p
    return {ZERO: x} if x else {}


def poly_add(x, y, f):
    out = x.copy()
    for mon, c in y.items():
        v = f.add(out.get(mon, 0), c)
        if v:
            out[mon] = v
        else:
            out.pop(mon, None)
    return out


def poly_neg(x, f):
    return {mon: f.sub(0, c) for mon, c in x.items()}


def poly_sub(x, y, f):
    return poly_add(x, poly_neg(y, f), f)


def poly_mul(x, y, f):
    out = {}
    for mx, cx in x.items():
        for my, cy in y.items():
            mon = tuple(a + b for a, b in zip(mx, my))
            value = f.add(out.get(mon, 0), f.mul(cx, cy))
            if value:
                out[mon] = value
            else:
                out.pop(mon, None)
    return out


def poly_scale(x, c, f):
    return {mon: f.mul(value, c) for mon, value in x.items() if value}


def variable(i, alpha, beta, f):
    inv = f.inv(alpha)
    basis = tuple(int(j == i) for j in range(3))
    return {ZERO: f.mul(-beta % f.p, inv), basis: inv}


def s3_polynomial(a, b, alpha, beta, f):
    x, y, z = [variable(i, alpha[i], beta[i], f) for i in range(3)]
    xy = poly_mul(x, y, f)
    summ = poly_add(x, y, f)
    term2 = poly_mul(poly_mul(poly_sub(x, y, f), poly_sub(x, y, f), f),
                     poly_mul(z, z, f), f)
    inner = poly_add(poly_mul(summ, poly_add(xy, poly_const(a, f.p), f), f),
                     poly_const(2 * b, f.p), f)
    term1 = poly_scale(poly_mul(inner, z, f), -2 % f.p, f)
    term0 = poly_sub(poly_mul(poly_sub(xy, poly_const(a, f.p), f),
                               poly_sub(xy, poly_const(a, f.p), f), f),
                     poly_scale(summ, 4 * b % f.p, f), f)
    return poly_add(poly_add(term2, term1, f), term0, f)


def s3_direct(x, y, z, a, b, f):
    xy = f.mul(x, y)
    summ = f.add(x, y)
    c2 = f.sqr(f.sub(x, y))
    c1 = f.sub(0, f.mul(2, f.add(f.mul(summ, f.add(xy, a)), 2 * b % f.p)))
    c0 = f.sub(f.sqr(f.sub(xy, a)), f.mul(4 * b % f.p, summ))
    return f.add(f.mul(f.add(f.mul(c2, z), c1), z), c0)


def s3_sparse(coeff, u, v, w, f):
    powers = ((1, u, f.sqr(u)), (1, v, f.sqr(v)), (1, w, f.sqr(w)))
    total = 0
    for (i, j, k), c in sorted(coeff.items()):
        term = f.mul(f.mul(f.mul(c, powers[0][i]), powers[1][j]), powers[2][k])
        total = f.add(total, term)
    return total


def affine(x, alpha, beta, f):
    return f.add(f.mul(alpha, x), beta)


def native_cost(a, b, f):
    s3_direct(2, 3, 5, a, b, f)
    return f.row()["fp"]


def sparse_cost(coeff, f):
    s3_sparse(coeff, 2, 3, 5, f)
    return f.row()["fp"]


def run(panel, ordinal):
    p, a, b, r, n = panel
    g, base, q, scan, qscan, rejected = select(p, a, b, n)
    # The public generator/order are inputs; checking all r multiples is audit-only.
    order_audit = Field(p)
    point = None
    seen = set()
    for _ in range(r):
        assert point not in seen
        seen.add(point)
        point = ec_add(point, g, a, order_audit)
    assert point is None and len(seen) == r
    assert (p + 1 - r) % p != 0  # The trace is not 1: ordinary for p>3.

    pair_f = Field(p)
    pairs = {}
    for i, j in itertools.combinations(range(n), 2):
        pt = ec_add(base[i], base[j], a, pair_f)
        pairs.setdefault(pt, []).append((1 << i) | (1 << j))
    nodes = sorted({pt[0] for pt in pairs if pt is not None})
    m = len(nodes)
    translation = Field(p)
    targets = [ec_add(q, neg(pt, translation), a, translation) for pt in pairs]
    roots = sorted({pt[0] for pt in targets if pt is not None})
    t = len(roots)

    support_audit = Field(p)
    support = set()
    excluded = {None, *base}
    exceptional = 0
    for ids in itertools.combinations(range(n), 6):
        result = None
        for i in ids:
            result = ec_add(result, base[i], a, support_audit)
        if result in excluded:
            exceptional += 1
        else:
            support.add(result)
    p_rel = len(support) / (r - 1 - n)
    assert p_rel > 0

    alpha = INPUTS["affine_alpha"]
    beta = INPUTS["affine_beta"]
    build = Field(p)
    candidate = s3_polynomial(a, b, alpha, beta, build)
    native_poly = s3_polynomial(a, b, [1, 1, 1], [0, 0, 0], Field(p))
    degree = [max(mon[i] for mon in candidate) for i in range(3)]
    assert degree == [2, 2, 2]
    mapping = Field(p)
    us = [affine(x, alpha[0], beta[0], mapping) for x in nodes]
    vs = [affine(x, alpha[1], beta[1], mapping) for x in nodes]
    ws = [affine(x, alpha[2], beta[2], mapping) for x in roots]

    native_meter = Field(p)
    sparse_meter = Field(p)
    checked = 0
    limit = m * m * t if ordinal == 0 else min(128, m * m * t)
    for i, j, k in itertools.product(range(m), range(m), range(t)):
        x = s3_direct(nodes[i], nodes[j], roots[k], a, b, native_meter)
        y = s3_sparse(candidate, us[i], vs[j], ws[k], sparse_meter)
        assert x == y, (panel, i, j, k, x, y)
        checked += 1
        if checked == limit:
            break
    assert checked == limit
    one_native = native_cost(a, b, Field(p))
    one_sparse = sparse_cost(candidate, Field(p))
    assert native_meter.row()["fp"] == checked * one_native
    assert sparse_meter.row()["fp"] == checked * one_sparse

    cells = m * m * t
    common = sum(f.row()["fp"] for f in (scan, qscan, pair_f, translation))
    # Each cell contributes a product factor to H_Q; grant its initialization free.
    product_fp = cells
    direct_full = common + cells * one_native + product_fp
    candidate_full = common + build.row()["fp"] + mapping.row()["fp"] + cells * one_sparse + product_fp
    best = min(direct_full, candidate_full)
    return dict(p=p, a=a, b=b, r=r, n=n, q=q, q_in_support=q in support,
                base_rejections=rejected, distinct_pair_points=len(pairs),
                pair_identity=int(None in pairs), pair_x=m, translated_x=t,
                translated_identity=sum(pt is None for pt in targets),
                six_subsets=math.comb(n, 6), six_excluded=exceptional,
                six_support=len(support), eligible=r-1-n, p_rel=p_rel,
                native_support=len(native_poly), affine_support=len(candidate),
                affine_multidegree=degree, checked_triples=checked,
                grid_triples=cells, one_native_fp=one_native,
                one_affine_sparse_fp=one_sparse, common_fp=common,
                affine_build_fp=build.row()["fp"], affine_map_fp=mapping.row()["fp"],
                product_fp=product_fp, direct_full_grid_fp=direct_full,
                affine_full_grid_fp=candidate_full,
                best_full_grid_fp=best,
                optimistic_n_success_over_sqrt_r=n * best / p_rel / math.sqrt(r),
                scan_ops=scan.row(), query_scan_ops=qscan.row(),
                pair_ops=pair_f.row(), translation_ops=translation.row(),
                build_ops=build.row(), map_ops=mapping.row(),
                order_audit_ops_not_charged=order_audit.row(),
                support_audit_ops_not_charged=support_audit.row(),
                peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__ == "__main__":
    for ordinal, panel in enumerate(INPUTS["panel"]):
        print(json.dumps(run(panel, ordinal), sort_keys=True), flush=True)
