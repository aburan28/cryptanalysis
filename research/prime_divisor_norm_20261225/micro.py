#!/usr/bin/env python3
"""Counted Picard-versus-effective-divisor six-summand microgate."""
import argparse
import itertools
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

from field import Ops, generator, neg, rhs, stream


def base_points(p, a, b, B):
    op = Ops(p)
    points = []
    rejected = defaultdict(int)
    for x in range(p // 2):
        y = op.sqrt(rhs(op, x, a, b))
        if y is None or y == 0:
            rejected['nonsquare_or_torsion'] += 1
            continue
        points.append((x, min(y, p - y)))
        if len(points) == B:
            break
    assert len(points) == B
    return points, {'fp_ops': op.fp(), 'counts': op.snap(), 'rejected': dict(rejected)}


def triples(p, a, points):
    op = Ops(p)
    rows = []
    table = defaultdict(list)
    for labels in itertools.combinations(range(len(points)), 3):
        T = op.add(op.add(points[labels[0]], points[labels[1]], a), points[labels[2]], a)
        rows.append((labels, T))
        table[T].append(labels)
    return rows, table, {'fp_ops': op.fp(), 'counts': op.snap(),
                         'triples': len(rows), 'distinct_full_points': len(table)}


def poly_mul(op, left, right):
    out = [0] * (len(left) + len(right) - 1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            out[i + j] = op.A(out[i + j], op.M(x, y))
    return out


def norm_polynomial(p, rows):
    op = Ops(p)
    level = [[(-T[0]) % p, 1] for _, T in rows if T is not None]
    infinity = len(rows) - len(level)
    while len(level) > 1:
        next_level = []
        for i in range(0, len(level), 2):
            next_level.append(poly_mul(op, level[i], level[i + 1])
                              if i + 1 < len(level) else level[i])
        level = next_level
    coefficients = level[0] if level else [1]
    assert len(coefficients) - 1 + infinity == len(rows)
    return coefficients, {'fp_ops': op.fp(), 'counts': op.snap(),
                          'affine_degree': len(coefficients) - 1,
                          'infinity_multiplicity': infinity}


def target_universe_and_samples(p, a, b, n, forbidden):
    audit = Ops(p)
    universe = set()
    for x in range(p // 2, p):
        y = audit.sqrt(rhs(audit, x, a, b))
        if y is not None and y != 0:
            Q = (x, min(y, p - y))
            if Q not in forbidden:
                universe.add(Q)
    op = Ops(p)
    rng = stream('target', p)
    seen = set()
    samples = []
    rejected = defaultdict(int)
    previous = 0
    while len(samples) < n:
        x = rng.randrange(p // 2, p)
        if x in seen:
            rejected['duplicate_x'] += 1
            continue
        seen.add(x)
        y = op.sqrt(rhs(op, x, a, b))
        if y is None or y == 0:
            rejected['nonsquare_or_torsion'] += 1
            continue
        Q = (x, min(y, p - y))
        if Q in forbidden:
            rejected['forbidden'] += 1
            continue
        samples.append({'Q': Q, 'selection_fp_ops': op.fp() - previous})
        previous = op.fp()
    assert all(tuple(x['Q']) in universe for x in samples)
    return universe, samples, {'fp_ops': op.fp(), 'counts': op.snap(),
                               'rejected': dict(rejected),
                               'universe_audit_fp_ops_not_charged': audit.fp()}


def six_support(p, a, points, forbidden, universe):
    op = Ops(p)
    support = set()
    target_support = set()
    for labels in itertools.combinations(range(len(points)), 6):
        Q = None
        for i in labels:
            Q = op.add(Q, points[i], a)
        if Q not in forbidden:
            support.add(Q)
            if Q in universe:
                target_support.add(Q)
    return support, target_support, {'fp_ops_validation_only': op.fp(),
                                     'six_combinations': math.comb(len(points), 6)}


def query(p, a, points, rows, table, Q):
    op = Ops(p)
    lookups = 0
    matches = 0
    witness = None
    for left, T in rows:
        residual = op.add(Q, neg(T, p), a)
        lookups += 1
        for right in table.get(residual, ()):
            matches += 1
            if len(set(left + right)) != 6:
                continue
            labels = tuple(sorted(left + right))
            check = None
            for i in labels:
                check = op.add(check, points[i], a)
            assert check == Q
            witness = labels
            break
        if witness is not None:
            break
    return witness, {'fp_ops': op.fp(), 'counts': op.snap(),
                     'lookups': lookups, 'matches': matches}


def picard_collision(p, a, b, points, rows):
    op = Ops(p)
    original_sum = None
    for P in points:
        original_sum = op.add(original_sum, P, a)
    predicted = op.scalar(original_sum, math.comb(len(points) - 1, 2), a)
    direct = None
    for _, T in rows:
        direct = op.add(direct, T, a)
    assert direct == predicted
    rng = stream('picard-collision', p)
    trial_count = 0
    while trial_count < 128:
        trial_count += 1
        x = rng.randrange(p // 2, p)
        y = op.sqrt(rhs(op, x, a, b))
        if y is None or y == 0:
            continue
        T = (x, min(y, p - y))
        changed = list(points)
        changed[0] = op.add(points[0], T, a)
        changed[1] = op.add(points[1], neg(T, p), a)
        if None in changed or len(set(changed)) != len(changed):
            continue
        break
    else:
        raise RuntimeError('no valid sum-preserving base transform')
    new_sum = None
    for P in changed:
        new_sum = op.add(new_sum, P, a)
    assert new_sum == original_sum
    other, _, other_cost = triples(p, a, changed)
    other_support = {T for _, T in other}
    original_support = {T for _, T in rows}
    difference = original_support ^ other_support
    return {'same_picard_class': True, 'different_full_support': bool(difference),
            'symmetric_difference_size': len(difference),
            'witness_point': min(difference, key=str) if difference else None,
            'replacement_T': T, 'replacement_points': changed[:2],
            'trial_count': trial_count, 'fp_ops': op.fp() + other_cost['fp_ops']}


def retained_bytes(*objects):
    seen = set()
    def rec(obj):
        if id(obj) in seen:
            return 0
        seen.add(id(obj))
        out = sys.getsizeof(obj)
        if isinstance(obj, dict):
            out += sum(rec(k) + rec(v) for k, v in obj.items())
        elif isinstance(obj, (list, tuple, set)):
            out += sum(rec(v) for v in obj)
        return out
    return sum(rec(obj) for obj in objects)


def curve_run(c, n):
    p, a, b, r = (c[k] for k in ('p', 'a', 'b', 'r'))
    assert p != r and (4 * a**3 + 27 * b**2) % p
    op = Ops(p)
    G = generator(op, a, b)
    assert op.scalar(G, r, a) is None
    B = 2
    while B**6 < 729 * r:
        B += 1
    points, base_cost = base_points(p, a, b, B)
    rows, table, triple_cost = triples(p, a, points)
    polynomial, norm_cost = norm_polynomial(p, rows)
    collision = picard_collision(p, a, b, points, rows)
    forbidden = {None, G, *points}
    universe, targets, target_cost = target_universe_and_samples(p, a, b, n, forbidden)
    support, target_support, support_cost = six_support(p, a, points, forbidden, universe)
    samples = []
    for tr in targets:
        Q = tuple(tr['Q'])
        witness, result = query(p, a, points, rows, table, Q)
        assert (witness is not None) == (Q in support)
        samples.append({'Q': Q, 'witness': witness, 'query': result,
                        'selection_fp_ops': tr['selection_fp_ops']})
    p_rel = len(target_support) / len(universe)
    mean_query = sum(x['query']['fp_ops'] for x in samples) / len(samples)
    mean_selection = target_cost['fp_ops'] / len(samples)
    setup = op.fp() + base_cost['fp_ops'] + triple_cost['fp_ops'] + norm_cost['fp_ops']
    gate = setup + B * (mean_query + mean_selection) / p_rel if p_rel else None
    hash_only_gate = gate - norm_cost['fp_ops'] if gate is not None else None
    return {'p': p, 'a': a, 'b': b, 'r': r, 'G': G, 'B': B,
            'points': points, 'triples': rows, 'norm_coefficients': polynomial,
            'generator_fp_ops': op.fp(), 'base_cost': base_cost,
            'triple_cost': triple_cost, 'norm_cost': norm_cost,
            'picard_collision': collision, 'target_cost': target_cost,
            'support_audit': support_cost, 'support_size': len(support),
            'target_support_size': len(target_support), 'eligible': len(universe),
            'p_rel': p_rel, 'p_rel_upper': min(1, math.comb(B, 6) / len(universe)),
            'targets': targets, 'samples': samples, 'mean_query_fp_ops': mean_query,
            'mean_selection_fp_ops': mean_selection, 'setup_fp_ops': setup,
            'gate_fp_ops': gate, 'hash_only_gate_fp_ops': hash_only_gate,
            'retained_python_bytes': retained_bytes(points, rows, table, polynomial)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--stage', choices=('dev', 'final'), required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    curves = json.loads(Path(__file__).with_name('curves.json').read_text())
    chosen = curves[:2] if args.stage == 'dev' else curves[2:]
    n = 32 if args.stage == 'dev' else 64
    out = {'schema': 'prime-divisor-norm-micro/v1', 'stage': args.stage,
           'curves': [curve_run(c, n) for c in chosen]}
    with open(args.output, 'w') as fh:
        json.dump(out, fh, sort_keys=True, indent=2)
        fh.write('\n')
    for row in out['curves']:
        print(row['r'], row['B'], row['norm_cost']['affine_degree'],
              row['p_rel'], row['gate_fp_ops'], row['picard_collision']['symmetric_difference_size'])


if __name__ == '__main__':
    main()
