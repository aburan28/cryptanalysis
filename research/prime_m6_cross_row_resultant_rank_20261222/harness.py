#!/usr/bin/env python3
"""Exact toy screen of cross-row six-summand resultant separability."""
import itertools
import json
import math
import resource
from pathlib import Path

from arith import Field, at_x, add, neg, digest_points

HERE = Path(__file__).resolve().parent
PANEL = json.loads((HERE / "INPUTS.json").read_text())["panel"]


def setup(p, a, b, r, n):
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
    base = points[1:]
    target_scan = Field(p)
    for x in range(p // 2, p):
        q = at_x(p, a, b, x, target_scan)
        if q is not None:
            break
    assert q not in base
    pair_ops = Field(p)
    pairs = {}
    for i, j in itertools.combinations(range(n), 2):
        point = add(base[i], base[j], a, pair_ops)
        pairs.setdefault(point, []).append((1 << i) | (1 << j))
    audit = Field(p)
    excluded = {None, *base}
    support = set()
    for ids in itertools.combinations(range(n), 6):
        point = None
        for j in ids:
            point = add(point, base[j], a, audit)
        if point not in excluded:
            support.add(point)
    translate = Field(p)
    translated = [add(q, neg(c, translate), a, translate) for c in pairs]
    nodes = sorted({c[0] for c in pairs if c is not None})
    roots = sorted({z[0] for z in translated if z is not None})
    return dict(base=base, q=q, pairs=pairs, support=support, nodes=nodes,
                roots=roots, pair_ops=pair_ops, translate=translate, scan=scan,
                target_scan=target_scan, audit=audit, rejected=rejected,
                translated_zero=sum(z is None for z in translated))


def s3_coeff(u, v, a, b, f):
    uv = f.mul(u, v)
    usv = f.add(u, v)
    c2 = f.sqr(f.sub(u, v))
    inner = f.add(f.mul(usv, f.add(uv, a)), (2*b) % f.p)
    c1 = f.sub(0, f.mul(2, inner))
    c0 = f.sub(f.sqr(f.sub(uv, a)), f.mul((4*b) % f.p, usv))
    return c2, c1, c0


def construct_fq(roots, p):
    f = Field(p)
    coeffs = [1]
    for z in roots:
        next_coeffs = [0] * (len(coeffs) + 1)
        for i, coefficient in enumerate(coeffs):
            next_coeffs[i] = f.sub(next_coeffs[i], f.mul(z, coefficient))
            next_coeffs[i+1] = f.add(next_coeffs[i+1], coefficient)
        coeffs = next_coeffs
    return coeffs, f


def grid(nodes, roots, a, b, p):
    f = Field(p)
    matrix = []
    zeros = 0
    for u in nodes:
        row = []
        for v in nodes:
            c2, c1, c0 = s3_coeff(u, v, a, b, f)
            value = 1
            for z in roots:
                factor = f.add(f.mul(f.add(f.mul(c2, z), c1), z), c0)
                value = f.mul(value, factor)
            row.append(value)
            zeros += value == 0
        matrix.append(row)
    return matrix, zeros, f


def matrix_rank(matrix, p):
    f = Field(p)
    data = [row[:] for row in matrix]
    n = len(data)
    rank = 0
    pivots = []
    for col in range(n):
        pivot = next((i for i in range(rank, n) if data[i][col]), None)
        if pivot is None:
            continue
        data[rank], data[pivot] = data[pivot], data[rank]
        inv = f.inv(data[rank][col])
        for j in range(col, n):
            data[rank][j] = f.mul(data[rank][j], inv)
        for i in range(rank + 1, n):
            factor = data[i][col]
            if factor:
                for j in range(col, n):
                    data[i][j] = f.sub(data[i][j], f.mul(factor, data[rank][j]))
        pivots.append(col)
        rank += 1
        if rank == n:
            break
    return rank, pivots, f


def run(panel):
    p, a, b, r, n = panel
    s = setup(*panel)
    m = len(s["nodes"])
    fq_coeffs, fq_ops = construct_fq(s["roots"], p)
    assert len(fq_coeffs) == len(s["roots"]) + 1 and fq_coeffs[-1] == 1
    matrix, zeros, evaluation = grid(s["nodes"], s["roots"], a, b, p)
    rank, pivots, elimination = matrix_rank(matrix, p)
    p_num = len(s["support"])
    p_den = r - 1 - n
    assert p_num > 0
    p_rel = p_num / p_den
    cold_fp = sum(x.row()["fp"] for x in (s["scan"], s["target_scan"],
                  s["pair_ops"], s["translate"], fq_ops, evaluation, elimination))
    words_min = 2*m*rank
    optimistic = n*words_min/p_rel
    measured = n*cold_fp/p_rel
    return dict(p=p, a=a, b=b, r=r, n=n, q=s["q"],
                pair_full=len(s["pairs"]), pair_x=m, pair_zero=int(None in s["pairs"]),
                translated_distinct_x=len(s["roots"]), translated_zero=s["translated_zero"],
                six_support=p_num, six_support_sha256=digest_points(s["support"]),
                six_subsets=math.comb(n, 6), eligible=p_den, p_rel_num=p_num,
                p_rel_den=p_den, p_rel=p_rel, q_hit=s["q"] in s["support"],
                rank=rank, rank_deficiency=m-rank, pivots=pivots,
                grid_zero_cells=zeros, grid_cells=m*m,
                min_separable_factor_words=words_min,
                optimistic_n_relations_words=optimistic,
                optimistic_words_over_sqrt_r=optimistic/math.sqrt(r),
                measured_n_relations_fp=measured,
                measured_fp_over_sqrt_r=measured/math.sqrt(r),
                cold_fp=cold_fp, base_rejections=s["rejected"],
                base_scan_ops=s["scan"].row(), target_scan_ops=s["target_scan"].row(),
                pair_ops=s["pair_ops"].row(), translation_ops=s["translate"].row(),
                fq_ops=fq_ops.row(), evaluation_ops=evaluation.row(), elimination_ops=elimination.row(),
                support_audit_ops_not_charged=s["audit"].row(),
                peak_matrix_words=m*m, peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__ == "__main__":
    for panel in PANEL:
        print(json.dumps(run(panel), sort_keys=True), flush=True)
