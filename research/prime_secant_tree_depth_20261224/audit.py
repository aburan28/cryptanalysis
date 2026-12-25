#!/usr/bin/env python3
"""Independent affine-law replay of the frozen positive secant closure."""
import argparse
import gzip
import json
from collections import defaultdict

from screen import Ops, build_base, enumerate_points, rho, rho_plain, rho_with_fresh_walks, span_test, tree_prefixes


def independent_add(P, Q, a, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x == u and (y + v) % p == 0:
        return None
    if P == Q:
        slope = ((3 * x * x + a) * pow(2 * y, -1, p)) % p
    else:
        slope = ((v - y) * pow(u - x, -1, p)) % p
    z = (slope * slope - x - u) % p
    return z, (slope * (x - z) - y) % p


def audit(summary_path, raw_path):
    summary = json.load(open(summary_path, encoding='utf-8'))
    heldouts = {c['p']: tuple(c['heldout_target']) for c in summary['curves']}
    counts = defaultdict(lambda: [0, 0])
    positives = set()
    with gzip.open(raw_path, 'rt', encoding='utf-8') as stream:
        for line in stream:
            row = json.loads(line)
            assert tuple(row['target']) != heldouts[row['p']]
            key = row['p'], row['depth']
            counts[key][0] += 1
            counts[key][1] += int(row['closed'])
            if row['closed']:
                positives.add((row['p'], tuple(row['target'])))
    for curve in summary['curves']:
        for depth in curve['summary']:
            assert counts[curve['p'], depth['depth']] == [depth['queries'], depth['hits']]
    checked = []
    for p, target in sorted(positives):
        curve = next(c for c in summary['curves'] if c['p'] == p)
        a, b, r, n = curve['a'], curve['b'], curve['r'], curve['base_size']
        points = enumerate_points(p, a, b)
        G = points[0]
        base, _ = build_base(Ops(p), a, b, n)
        table, P = {}, None
        for k in range(r):
            table[P] = k
            P = independent_add(P, G, a, p)
        assert len(table) == r and P is None
        table_op, P = Ops(p), None
        for k in range(r):
            assert table[P] == k
            P = table_op.point_add(P, G, a)
        assert P is None
        prefixes, rows = tree_prefixes(p, a, b, r, base, target, summary['policy'])
        assert any(item['closed'] for item in prefixes)
        for triple in rows:
            assert independent_add(independent_add(triple[0], triple[1], a, p),
                                   triple[2], a, p) is None
        base_logs = {P: table[P] for P in base}
        span = span_test(rows, base, target, r, base_logs)
        candidate_k = span['candidate_log']
        assert candidate_k is not None and candidate_k == table[target]
        check, P = None, G
        k = candidate_k
        while k:
            if k & 1:
                check = independent_add(check, P, a, p)
            k >>= 1
            if k:
                P = independent_add(P, P, a, p)
        assert check == target
        rho_op, plain_op = Ops(p), Ops(p)
        rho_k = rho_with_fresh_walks(rho, rho_op, G, target, a, r,
                                     20261224 + p)
        assert rho_k == candidate_k
        assert rho_with_fresh_walks(rho_plain, plain_op, G, target, a, r,
                                    20261224 + p) == candidate_k
        checked.append(dict(p=p, target=list(target), log=candidate_k,
                            rows=len(rows), base_size=n,
                            cold_table_entries=r, cold_table_fp_ops=table_op.price(),
                            rho_neg_fp_ops=rho_op.price(),
                            rho_plain_fp_ops=plain_op.price(),
                            rho_best_fp_ops=min(rho_op.price(), plain_op.price())))
    return dict(schema='prime-secant-tree-depth-audit/v1',
                summary_policy=summary['policy'], raw_rows=sum(x[0] for x in counts.values()),
                positive_target_count=len(positives), checked=checked)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('summary')
    ap.add_argument('raw_gzip')
    args = ap.parse_args()
    print(json.dumps(audit(args.summary, args.raw_gzip), indent=2))
