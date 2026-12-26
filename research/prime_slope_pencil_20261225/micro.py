#!/usr/bin/env python3
"""Counted secant-slope pencil screen; no logarithm enters the selector."""
import argparse
import itertools
import json
import math
import random
import sys
from collections import defaultdict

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


def all_secants(p, a, points):
    op = Ops(p)
    rows = []
    for i, j in itertools.combinations(range(len(points)), 2):
        x, y = points[i]
        u, v = points[j]
        assert x != u
        slope = op.M(op.D(v, y), op.I(op.D(u, x)))
        rows.append((i, j, slope))
    return rows, {'fp_ops': op.fp(), 'counts': op.snap(), 'tested': len(rows)}


def targets(p, a, b, n, forbidden):
    op = Ops(p)
    rng = stream('target', p)
    seen = set()
    out = []
    rejected = defaultdict(int)
    last = 0
    while len(out) < n:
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
        out.append({'Q': Q, 'selection_fp_ops': op.fp() - last})
        last = op.fp()
    return out, {'fp_ops': op.fp(), 'counts': op.snap(), 'rejected': dict(rejected)}


def compatible(pairs, labels):
    return len({v for k in labels for v in pairs[k]}) == 6


def arm(p, a, r, points, secants, mask, workload, forbidden, target_universe):
    pairs = [(i, j) for i, j, slope in secants if slope in mask]
    op = Ops(p)
    atoms = [op.add(points[i], points[j], a) for i, j in pairs]
    atom_cost = {'fp_ops': op.fp(), 'counts': op.snap()}
    op = Ops(p)
    table = defaultdict(list)
    for i, j in itertools.combinations(range(len(atoms)), 2):
        if len(set(pairs[i] + pairs[j])) != 4:
            continue
        table[op.add(atoms[i], atoms[j], a)].append((i, j))
    table_cost = {'fp_ops': op.fp(), 'counts': op.snap(),
                  'entries': sum(map(len, table.values())), 'keys': len(table)}
    op = Ops(p)
    support = set()
    admissible = 0
    for labels in itertools.combinations(range(len(atoms)), 3):
        if not compatible(pairs, labels):
            continue
        admissible += 1
        Q = op.add(op.add(atoms[labels[0]], atoms[labels[1]], a), atoms[labels[2]], a)
        if Q not in forbidden:
            support.add(Q)
    audit_cost = {'fp_ops_validation_only': op.fp(), 'admissible_triples': admissible}
    samples = []
    for tr in workload:
        Q = tuple(tr['Q'])
        op = Ops(p)
        lookups = 0
        matches = 0
        witness = None
        for k, atom in enumerate(atoms):
            residual = op.add(Q, neg(atom, p), a)
            lookups += 1
            for i, j in table.get(residual, ()):
                matches += 1
                if not compatible(pairs, (i, j, k)):
                    continue
                labels = tuple(sorted((i, j, k)))
                check = None
                for label in labels:
                    for v in pairs[label]:
                        check = op.add(check, points[v], a)
                assert check == Q
                witness = labels
                break
            if witness is not None:
                break
        assert (witness is not None) == (Q in support)
        samples.append({'Q': Q, 'witness': witness, 'fp_ops': op.fp(),
                        'counts': op.snap(), 'lookups': lookups, 'matches': matches,
                        'selection_fp_ops': tr['selection_fp_ops']})
    target_support = support & target_universe
    p_rel = len(target_support) / len(target_universe)
    mean = sum(row['fp_ops'] for row in samples) / len(samples)
    # The gate grants every hit a new independent row and omits matrix/descent.
    setup = atom_cost['fp_ops'] + table_cost['fp_ops']
    gate = setup + len(points) * mean / p_rel if p_rel else None
    retained = sys.getsizeof(pairs) + sys.getsizeof(atoms) + sys.getsizeof(table)
    retained += sum(sys.getsizeof(v) for v in table.values())
    return {'pairs': pairs, 'atoms': atoms, 'K': len(atoms), 'mask_size': len(mask),
            'atom_cost': atom_cost, 'table_cost': table_cost, 'audit_cost': audit_cost,
            'support_size': len(support), 'target_support_size': len(target_support),
            'eligible': len(target_universe), 'p_rel': p_rel,
            'p_rel_upper': math.comb(len(atoms), 3) / len(target_universe) if len(atoms) >= 3 else 0,
            'N_relations_optimistic': len(points), 'mean_query_fp_ops': mean,
            'setup_fp_ops_without_shared': setup, 'gate_fp_ops_without_shared': gate,
            'retained_python_bytes_lower_bound': retained, 'samples': samples}


def run_curve(c, n):
    p, a, b, r = (c[k] for k in ('p', 'a', 'b', 'r'))
    assert p != r and (4 * a**3 + 27 * b**2) % p
    op = Ops(p)
    G = generator(op, a, b)
    assert op.scalar(G, r, a) is None
    B = 2
    while B**6 < 4096 * r:
        B += 1
    L = min(p - 1, 8 * B * B)
    points, base_cost = base_points(p, a, b, B)
    secants, slope_cost = all_secants(p, a, points)
    random_mask = set(stream('mask', p).sample(range(p), L))
    forbidden = {None, G, *points}
    workload, target_cost = targets(p, a, b, n, forbidden)
    audit_op = Ops(p)
    target_universe = set()
    for x in range(p // 2, p):
        y = audit_op.sqrt(rhs(audit_op, x, a, b))
        if y is not None and y != 0:
            Q = (x, min(y, p - y))
            if Q not in forbidden:
                target_universe.add(Q)
    assert all(tuple(tr['Q']) in target_universe for tr in workload)
    selected = arm(p, a, r, points, secants, set(range(L)), workload, forbidden, target_universe)
    control = arm(p, a, r, points, secants, random_mask, workload, forbidden, target_universe)
    shared = op.fp() + base_cost['fp_ops'] + slope_cost['fp_ops']
    selection_mean = target_cost['fp_ops'] / len(workload)
    for out in (selected, control):
        if out['gate_fp_ops_without_shared'] is not None:
            out['gate_fp_ops'] = (shared + out['setup_fp_ops_without_shared']
                                  + (out['mean_query_fp_ops'] + selection_mean) * B / out['p_rel'])
        else:
            out['gate_fp_ops'] = None
    return {'p': p, 'a': a, 'b': b, 'r': r, 'G': G, 'B': B, 'L': L,
            'points': points, 'base_cost': base_cost, 'slope_cost': slope_cost,
            'target_cost': target_cost, 'target_selection_mean_fp_ops': selection_mean,
            'target_universe_size': len(target_universe),
            'target_universe_audit_fp_ops_not_charged': audit_op.fp(),
            'generator_fp_ops': op.fp(),
            'forbidden_size': len(forbidden), 'targets': workload,
            'selected': selected, 'random_slope': control}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--stage', choices=('dev', 'final'), required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    from pathlib import Path
    curves = json.loads(Path(__file__).with_name('curves.json').read_text())
    subset = curves[:2] if args.stage == 'dev' else curves[2:]
    n = 32 if args.stage == 'dev' else 64
    out = {'schema': 'prime-slope-pencil-micro/v1', 'stage': args.stage,
           'curves': [run_curve(c, n) for c in subset]}
    with open(args.output, 'w') as fh:
        json.dump(out, fh, sort_keys=True, indent=2)
        fh.write('\n')
    for row in out['curves']:
        print(row['r'], row['B'], row['L'], row['selected']['K'],
              row['selected']['p_rel'], row['selected']['gate_fp_ops'])


if __name__ == '__main__':
    main()
